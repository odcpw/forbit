// Heliocentric positions and velocities, ICRS axes, AU and days.
// Planet rows contain G*m and positions at every half step, then the
// indirect acceleration (negative acceleration of the origin).
#include <cmath>
struct Vec {
  double x, y, z;
};
static inline Vec operator+(Vec a, Vec b) {
  return {a.x + b.x, a.y + b.y, a.z + b.z};
}
static inline Vec operator-(Vec a, Vec b) {
  return {a.x - b.x, a.y - b.y, a.z - b.z};
}
static inline Vec operator*(Vec a, double t) {
  return {a.x * t, a.y * t, a.z * t};
}
static inline Vec term(Vec r, double gm) {
  const double q = r.x * r.x + r.y * r.y + r.z * r.z;
  return r * (gm / (q * std::sqrt(q)));
}
static inline Vec acc(Vec x, const double *p) {
  Vec a = term(x, -0.0002959122082855911);
  for (int i = 0; i < 9; i++, p += 4)
    a = a + term(Vec{p[1], p[2], p[3]} - x, p[0]);
  return a + Vec{p[0], p[1], p[2]};
}
extern "C" void advance(int n, double *s, int steps, double h,
                        const double *planets) {
  for (int i = 0; i < n; i++, s += 6) {
    Vec x{s[0], s[1], s[2]}, v{s[3], s[4], s[5]};
    const double *p = planets;
    for (int j = 0; j < steps; j++, p += 78) {
      const Vec a = acc(x, p), u = v + a * (h / 2);
      const Vec b = acc(x + v * (h / 2), p + 39), w = v + b * (h / 2);
      const Vec c = acc(x + u * (h / 2), p + 39), z = v + c * h;
      const Vec d = acc(x + w * h, p + 78);
      x = x + (v + (u + w) * 2 + z) * (h / 6);
      v = v + (a + (b + c) * 2 + d) * (h / 6);
    }
    s[0] = x.x;
    s[1] = x.y;
    s[2] = x.z;
    s[3] = v.x;
    s[4] = v.y;
    s[5] = v.z;
  }
}
