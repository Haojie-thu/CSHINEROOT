// Backward-compatible wrapper generating the default CSHINE+ (v2030_plus) geometry files:
//   geometry/cshine_plus_{ssd,gamma,neutron,t0multi}.root
// For versioned campaigns (v2024, v2027, v2030_plus), see geometry/create_cshine_geo.C.

#include "create_cshine_geo.C"

void create_cshine_plus_geo() {
  create_cshine_geo("v2030_plus", "cshine_plus");
}
