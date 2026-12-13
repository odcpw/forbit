"""Bounded reads of ESA's Gaia DR4 epoch astrometry and single-lined velocities."""

import hashlib
import json
import re
import tempfile
from urllib.request import Request, urlopen

from common import RAW, archive_budget, atomic_write, utc, write_json
from archive import get, pointer

BASE = (
    "https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/"
)
COLUMNS = (
    "source_id",
    "transit_id",
    "obs_time_tcb",
    "obs_time_bary_corr",
    "scan_pos_angle",
    "parallax_factor_al",
    "centroid_pos_al",
    "centroid_pos_error_al",
    "used_by_agis_al",
)


RVS = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"
RV_COLUMNS = (
    "source_id",
    "transit_id",
    "obs_time_rv",
    "rv_validity_flag",
    "rv_assumed_sb2",
    "radial_velocity",
    "radial_velocity_error",
)


def region_files(index, source, base=BASE):
    # Gaia IDs start with a base HEALPix face and two bits per nested level.
    cell = format(source >> 59, "X") + "".join(
        str((source >> shift) & 3) for shift in range(57, 46, -2)
    )
    matches = {}
    for line in index.decode("ascii").splitlines():
        path, size = line.split()
        match = re.fullmatch(
            r"\./data/region=([0-9AB][0-3]{2,6})/sector_(\d{3})/"
            + re.escape(base.rstrip("/").split("/")[-1])
            + r"_\1_\2_\d{3}\.parquet",
            path,
        )
        if not match or not 8 < int(size) <= 1024**3 or path in matches:
            raise ValueError("Unexpected DR4 file index")
        if cell.startswith(match[1]):
            matches[path] = int(size)
    if not 1 <= len(matches) <= 100:
        raise ValueError("Unresolved DR4 region")
    return [(base + path[2:], size) for path, size in matches.items()]


def byte_range(refs, url, size, start, end, etag=None, *, cache=True):
    if not 0 <= start < end <= size or end - start > 48 * 1024**2:
        raise ValueError("Invalid Parquet byte range")
    span = f"{start}-{end - 1}"
    key = f"{url}#bytes={span}/{size}"
    if pointer(key).is_file():
        item = get(key, "text")
        data = (RAW / item["sha256"]).read_bytes()
    else:
        headers = {"User-Agent": "fOrbit/0.2 Gaia research", "Range": "bytes=" + span}
        if etag:
            headers["If-Match"] = etag
        with (
            archive_budget(url, lab=True),
            urlopen(Request(url, headers=headers), timeout=90) as r,
        ):
            tag = r.headers.get("ETag")
            if (
                r.status != 206
                or r.headers.get("Content-Range") != f"bytes {span}/{size}"
                or not tag
                or tag.startswith("W/")
                or (etag and tag != etag)
            ):
                raise ValueError("Changed or incomplete DR4 range response")
            data = r.read(end - start + 1)
        if len(data) != end - start:
            raise ValueError("Truncated DR4 range")
        digest = hashlib.sha256(data).hexdigest()
        item = dict(url=key, sha256=digest, bytes=len(data), etag=tag, accessed=utc())
        if cache:
            atomic_write(RAW / digest, data)
            write_json(pointer(key), item)
    if len(data) != end - start or (etag and etag != item["etag"]):
        raise ValueError("Inconsistent DR4 cache")
    refs.append(item)
    return data


def chunks(group, columns):
    """Join close columns so a selected row group only needs a few requests."""
    ranges = []
    names = set()
    for i in range(group.num_columns):
        col = group.column(i)
        name = col.path_in_schema.split(".")[0]
        if name not in columns:
            continue
        names.add(name)
        start = col.dictionary_page_offset or col.data_page_offset
        ranges.append((start, start + col.total_compressed_size))
    if names != set(columns) or len(ranges) != len(columns):
        raise ValueError("Unexpected DR4 column layout")
    merged = []
    for start, end in sorted(ranges):
        if (
            merged
            and start - merged[-1][1] < 1024**2
            and end - merged[-1][0] <= 48 * 1024**2
        ):
            merged[-1] = (merged[-1][0], end)
        else:
            merged.append((start, end))
    return merged


def golden(source, refs, fetch, *, spectroscopy=False):
    import pyarrow as pa
    import pyarrow.ipc as ipc

    # Keep the original typed CCD columns for this source. The other stars in
    # each selected row group would cost tens of MB per target indefinitely.
    base, columns = (RVS, RV_COLUMNS) if spectroscopy else (BASE, COLUMNS)
    key = base + f"#projection-v1={source}"
    if pointer(key).is_file():
        item = get(key, "text")
        projection = ipc.open_file(RAW / item["sha256"]).read_all()
    else:
        ranges = []
        parts = list(project(source, ranges, fetch, base, columns))
        if not parts:
            if spectroscopy:
                refs.extend(ranges)
                return [], pa.__version__
            raise ValueError("Source absent from DR4 Golden Sample")
        projection = pa.concat_tables(parts).replace_schema_metadata(
            {"ranges": json.dumps(ranges), "pyarrow": pa.__version__}
        )
        out = pa.BufferOutputStream()
        with ipc.new_file(out, projection.schema) as writer:
            writer.write_table(projection)
        data = out.getvalue().to_pybytes()
        digest = hashlib.sha256(data).hexdigest()
        item = dict(url=key, sha256=digest, bytes=len(data), accessed=utc())
        atomic_write(RAW / digest, data)
        write_json(pointer(key), item)
    refs.append(item)
    return projection.to_pylist(), projection.schema.metadata[b"pyarrow"].decode()


def project(source, refs, fetch, base, columns):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    index = fetch(refs, base + "_data_file_sizes.txt")
    volume = 0
    for url, size in region_files(index, source, base):
        # Inspect every file and row group. A source can span boundaries.
        tail = byte_range(refs, url, size, max(0, size - 65536), size)
        tag = refs[-1]["etag"]
        length = int.from_bytes(tail[-8:-4], "little") + 8
        if tail[-4:] != b"PAR1" or not 8 < length <= min(1024**2, size):
            raise ValueError("Invalid DR4 footer")
        if length > len(tail):
            tail = byte_range(refs, url, size, size - length, size, tag)
        meta = pq.read_metadata(pa.BufferReader(tail))
        for i in range(meta.num_row_groups):
            group = meta.row_group(i)
            column = group.column(1)
            stats = column.statistics
            if (
                column.path_in_schema != "source_id"
                or column.physical_type != "INT64"
                or not stats
                or not stats.has_min_max
                or stats.null_count
            ):
                raise ValueError("Unusable DR4 source index")
            if not stats.min <= source <= stats.max:
                continue
            # Read the ID column first so absent (e.g. faint) sources cost kilobytes.
            with tempfile.TemporaryFile() as f:
                f.truncate(size)
                start = column.dictionary_page_offset or column.data_page_offset
                f.seek(start)
                f.write(
                    byte_range(
                        refs,
                        url,
                        size,
                        start,
                        start + column.total_compressed_size,
                        tag,
                    )
                )
                table = pq.ParquetFile(
                    f, metadata=meta, pre_buffer=False, page_checksum_verification=True
                )
                ids = table.read_row_group(i, ["source_id"], use_threads=False)[
                    "source_id"
                ]
                selected = pc.equal(ids, source)
                if not pc.any(selected).as_py():
                    continue
                for a, b in chunks(group, columns):
                    volume += b - a
                    if volume > 200 * 1024**2 or group.total_byte_size > 400 * 1024**2:
                        raise ValueError("DR4 source exceeds local budget")
                    f.seek(a)
                    f.write(byte_range(refs, url, size, a, b, tag, cache=False))
                block = table.read_row_group(i, list(columns), use_threads=False)
                part = block.filter(selected)
                if (
                    part.num_rows > 600
                    or not pc.all(pc.equal(part["source_id"], source)).as_py()
                ):
                    raise ValueError("Invalid DR4 source projection")
                yield part
