"""Local by default. The station units opt into the current machine's tailnet."""

from ipaddress import IPv4Address, IPv4Network
import json
import os
import subprocess

PORT = 8147


def dashboard(mode):
    if mode == "local":
        return "127.0.0.1", {"127.0.0.1", "localhost"}
    if mode != "tailscale":
        raise ValueError("FORBIT_DASHBOARD must be local or tailscale")
    node = json.loads(
        subprocess.check_output(["tailscale", "status", "--json"], timeout=8)
    )["Self"]
    address = next(IPv4Address(ip) for ip in node["TailscaleIPs"] if ":" not in ip)
    if address not in IPv4Network("100.64.0.0/10"):
        raise ValueError("Expected a private Tailscale address")
    dns = node["DNSName"].rstrip(".").lower()
    if not dns:
        raise ValueError("Expected the local station DNS name")
    return str(address), {str(address), dns, dns.partition(".")[0]}


BIND, NAMES = dashboard(os.environ.get("FORBIT_DASHBOARD", "local"))
AUTHORITIES = frozenset(f"{host}:{PORT}" for host in NAMES)

if __name__ == "__main__":
    print(f"http://{BIND}:{PORT}")
