#include "../ziran_polygon.h"
#include <assert.h>

int main(void) {
  ZxPoint2f a = {0, 0}, b = {4, 0}, c = {0, 3}, p = {2, 0.75f};
  assert(zx_line_side(a, b, p) == 3 && zx_line_side(b, a, p) == -3);
  assert(zx_line_side(a, b, b) == 0);
  ZxPoint2f q = zx_segment_projection(a, b, p, 0);
  assert(q.x == 2 && q.y == 0);
  q = zx_segment_projection(a, b, p, 1);
  assert(q.x == 2 && q.y == 0);
  assert(zx_segment_projection(c, c, p, 0).y == 3);
  assert(zx_segment_projection(a, b, (ZxPoint2f){5, 1}, 0).x == 4);
  assert(zx_segment_projection(a, b, (ZxPoint2f){-1, 1}, 1).x == 0);
  ZxPoint2f low = {2, -1}, high = {2, 1}, far = {8, 1}, down = {0, -2};
  assert(zx_line_crossing(a, b, low, high, 2, &q) && q.x == 2 && q.y == 0);
  assert(!zx_line_crossing(a, b, high, far, 0, &q) && q.x == 2 && q.y == 0);
  assert(!zx_line_crossing(a, b, p, high, 2, &q));
  assert(zx_line_crossing(a, b, p, high, 1, &q) && q.x == 2 && q.y == 0);
  assert(!zx_line_crossing(a, b, far, (ZxPoint2f){8, -1}, 1, &q));
  assert(zx_line_crossing(a, b, far, (ZxPoint2f){8, -1}, 0, &q) && q.x == 8);
  assert(zx_line_crossing(a, b, b, c, 2, &q) && q.x == 4 && q.y == 0);
  assert(zx_line_parameter(a, b, high, down) == 0.5f);
  assert(zx_line_parameter(b, b, high, down) == -0.5f);
  assert(isinf(zx_line_parameter(a, b, c, b)));
  ZxPolygonMoments m = {0};
  zx_polygon_edge(&m, c, a);
  zx_polygon_edge(&m, a, b);
  zx_polygon_edge(&m, b, c);
  assert(m.twice_area == 12 && zx_polygon_centroid(m).x == 4.0f / 3);
  assert(zx_polygon_centroid(m).y == 1 && zx_triangle_centroid(a, b, c).y == 1);
  zx_polygon_edge(&m, c, b);
  assert(m.twice_area == 0 && zx_polygon_centroid(m).x == 0);
  assert(zx_horizontal_crossing(b, c, p) && !zx_horizontal_crossing(a, b, p));
  assert(zx_horizontal_crossing(b, c, a) && !zx_horizontal_crossing(b, c, c));
  assert(zx_triangle_area(c, b, a) == 6 && zx_triangle_turn(c, b, a) == -12);
  ZxPoint2f center;
  assert(zx_triangle_center(c, b, a, 0, &center));
  assert(center.x == 2 && center.y == 1.5f);
  assert(!zx_triangle_center(a, b, b, 0, &center) && center.x == 2);
  assert(zx_triangle_radius(a, b, c, 1e-6f) == 2.5f);
  assert(zx_triangle_radius(c, b, a, 1e-6f) == 2.5f);
  assert(zx_triangle_radius(a, c, b, 1e-6f) == 2.5f);
  ZxPoint2f w = zx_barycentric2f(p, a, b, c);
  assert(w.x == 0.5f && w.y == 0.25f);
  assert(zx_barycentric_value(w, a.x, b.x, c.x) == p.x);
  assert(isnan(zx_barycentric2f(a, a, a, c).x));
  ZxPoint2f t = zx_point2f_transform(b, a, (ZxPoint2f){2, 3}, c, 0, 1);
  assert(t.x == 0 && t.y == 11);
  assert(zx_lowest_positive_root(1, -5, 6) == 2);
  assert(zx_lowest_positive_root(-1, 5, -6) == 2);
  assert(zx_lowest_positive_root(0, 2, -8) == 4);
  assert(isnan(zx_lowest_positive_root(0, 0, 2)));
  assert(isnan(zx_lowest_positive_root(1, 0, 1)));
  assert(isnan(zx_lowest_positive_root(1, 2, 0)));
  return 0;
}
