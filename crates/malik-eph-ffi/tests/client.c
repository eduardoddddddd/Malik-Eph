/* Run by c_client.rs against the built shared library and a MephWriter pack. */
#include "malik_eph.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define ERROR_SLOT err, sizeof err
#define OK(call) do { if ((call) != MALIK_OK) { \
    fprintf(stderr, "%s failed: %s\n", #call, err); return 1; \
} } while (0)

int main(int argc, char **argv) {
    assert(argc == 2);
    char err[128];
    MalikEphHandle *h = NULL;
    const char *paths[] = { argv[1] };
    OK(malik_eph_open_paths(paths, 1, &h, ERROR_SLOT));
    assert(h != NULL && err[0] == 0);

    MalikDate date = {2000, 1, 1, 0.5}, round_trip;
    MalikJd now, a = {2451544, 0}, b = {2451546, 0}, event, another;
    OK(malik_eph_julday(date, MALIK_GREGORIAN, &now, ERROR_SLOT));
    assert(now.high + now.low == 2451545.0);
    OK(malik_eph_revjul(now, MALIK_AUTO, &round_trip, ERROR_SLOT));
    assert(round_trip.year == date.year && round_trip.day_fraction == date.day_fraction);

    MalikPosition p;
    uint32_t hip = 0;
    double offset = 0;
    OK(malik_eph_star_hip("Asellus Australis", &hip, ERROR_SLOT));
    assert(hip == 42911);
    OK(malik_eph_star_tt(h, hip, now, MALIK_TROPICAL, &p, ERROR_SLOT));
    OK(malik_eph_ayanamsa_tt(h, MALIK_AYA_TRUE_PUSHYA, now, &offset, ERROR_SLOT));
    assert(fabs(p.lon_deg - offset - 106) < 1e-10);
    OK(malik_eph_star_ut(h, hip, now, MALIK_TROPICAL, &p, ERROR_SLOT));
    OK(malik_eph_ayanamsa_ut(h, MALIK_AYA_TRUE_PUSHYA, now, &offset, ERROR_SLOT));
    assert(fabs(p.lon_deg - offset - 106) < 1e-10 && p.quality == MALIK_ANALYTICAL);
    OK(malik_eph_mean_ayanamsa_tt(MALIK_AYA_LAHIRI, now, &offset, ERROR_SLOT));
    assert(fabs(offset - 23.857092) < 1e-6);
    assert(malik_eph_star_hip("absent", &hip, ERROR_SLOT) == MALIK_NOT_FOUND && hip == 42911);
    assert(malik_eph_star_tt(h, 0, now, MALIK_ICRS, &p, ERROR_SLOT) == MALIK_NOT_FOUND);
    assert(malik_eph_star_hip(NULL, &hip, ERROR_SLOT) == MALIK_INVALID);
    assert(malik_eph_mean_ayanamsa_tt(12, now, &offset, ERROR_SLOT) == MALIK_INVALID);
    assert(fabs(offset - 23.857092) < 1e-6);
    OK(malik_eph_calc_ut(h, MALIK_MARS, now, MALIK_TROPICAL, &p, ERROR_SLOT));
    assert(fabs(p.lon_deg - 75) < 0.02 && p.quality == MALIK_INTEGRATED);
    OK(malik_eph_calc_tt(h, MALIK_SUN, now, MALIK_ICRS, &p, ERROR_SLOT));
    assert(fabs(p.distance_au - 1) < 1e-8);
    double gast;
    MalikHouses houses;
    OK(malik_eph_sidereal_time(now, &gast, ERROR_SLOT));
    OK(malik_eph_houses(now, 40, -3, MALIK_PLACIDUS, &houses, ERROR_SLOT));
    assert(houses.armc == gast - 3 && houses.asc == houses.cusps[0]);
    OK(malik_eph_houses_armc(gast, 40, 23.44, MALIK_EQUAL, &houses, ERROR_SLOT));
    assert(houses.armc == gast && houses.polar_fallback == 0 && houses.cusp_speeds[11] > 0);

    MalikObliquityNutation o, o_tt;
    MalikDirection dir, untouched = {1, 2};
    OK(malik_eph_obliquity_nutation_ut(now, &o, ERROR_SLOT));
    OK(malik_eph_obliquity_nutation_tt(now, &o_tt, ERROR_SLOT));
    assert(fabs(o.true_obliquity_deg - 23.4377) < 1e-4);
    assert(fabs(o.true_obliquity_deg - o.mean_obliquity_deg - o.nutation_obliquity_deg) < 1e-12);
    assert(fabs(o.nutation_longitude_deg - o_tt.nutation_longitude_deg) < 1e-6);
    OK(malik_eph_calc_ut(h, MALIK_MARS, now, MALIK_TROPICAL, &p, ERROR_SLOT));
    OK(malik_eph_cotrans(p.lon_deg, p.lat_deg, -o.true_obliquity_deg, &dir, ERROR_SLOT));
    OK(malik_eph_calc_ut(h, MALIK_MARS, now, MALIK_EQUATORIAL, &p, ERROR_SLOT));
    assert(fabs(dir.lon_deg - p.lon_deg) < 1e-10 && fabs(dir.lat_deg - p.lat_deg) < 1e-10);
    assert(malik_eph_cotrans(0, 91, 23, &untouched, ERROR_SLOT) == MALIK_INVALID);
    assert(untouched.lon_deg == 1 && untouched.lat_deg == 2);

    OK(malik_eph_solcross_ut(h, 0, a, b, &event, ERROR_SLOT));
    OK(malik_eph_longitude_crossing(h, MALIK_SUN, 0, a, b, &another, ERROR_SLOT));
    assert(event.high == another.high && event.low == another.low);
    OK(malik_eph_mooncross_ut(h, 0, a, b, &event, ERROR_SLOT));
    assert(fabs((event.high - now.high) + (event.low - now.low)) < 0.02);

    size_t n;
    MalikStation station;
    OK(malik_eph_stations(h, MALIK_MARS, a, b, &station, 1, &n, ERROR_SLOT));
    assert(n == 1 && station.kind == MALIK_RETROGRADE);
    MalikObserver site = {0, 80, 0};
    MalikHorizonOptions opts = {0, 1, 1010, 10};
    OK(malik_eph_rise_set_transit(h, MALIK_SUN, a, b, site, opts, NULL, 0, &n, ERROR_SLOT));
    assert(n >= 4);
    MalikHorizonEvent *events = calloc(n, sizeof *events);
    assert(events);
    events[0].kind = -1;
    size_t cap = n;
    assert(malik_eph_rise_set_transit(h, MALIK_SUN, a, b, site, opts, events, 1, &n, ERROR_SLOT) == MALIK_BUFFER);
    assert(n == cap && events[0].kind == -1 && err[0]);
    OK(malik_eph_rise_set_transit(h, MALIK_SUN, a, b, site, opts, events, cap, &n, ERROR_SLOT));
    assert(n == cap && events[0].kind >= 0 && events[n-1].jd.high >= 2451544);
    free(events);

    MalikEclipse eclipse;
    OK(malik_eph_solar_eclipses(h, a, b, &eclipse, 1, &n, ERROR_SLOT));
    assert(n == 1 && eclipse.body == MALIK_SUN && isnan(eclipse.umbral_magnitude));
    assert(eclipse.elements.l1 > 0 && eclipse.magnitude > 0);
    MalikLocalEclipse local;
    OK(malik_eph_local_eclipse(h, now, site, &local, ERROR_SLOT));
    assert(local.global.body == MALIK_SUN && local.visible && local.altitude_deg > 0);
    a.high += 15;
    b.high += 15;
    OK(malik_eph_lunar_eclipses(h, a, b, &eclipse, 1, &n, ERROR_SLOT));
    assert(n == 1 && eclipse.body == MALIK_MOON && eclipse.umbral_magnitude > 0);
    OK(malik_eph_close(h, ERROR_SLOT));

    FILE *f = fopen(argv[1], "rb");
    assert(f && fseek(f, 0, SEEK_END) == 0);
    long len = ftell(f);
    assert(len > 0);
    rewind(f);
    uint8_t *pack = malloc((size_t)len);
    assert(pack && fread(pack, 1, (size_t)len, f) == (size_t)len);
    fclose(f);
    OK(malik_eph_open_bytes(pack, (size_t)len, &h, ERROR_SLOT));
    free(pack);
    OK(malik_eph_calc_ut(h, MALIK_MOON, now, MALIK_TROPICAL, &p, ERROR_SLOT));
    assert(p.lon_speed_deg_per_day > 12);
    OK(malik_eph_close(h, NULL, 0));
    return 0;
}
