#ifndef MALIK_EPH_H
#define MALIK_EPH_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* C ABI v1. Default C calling convention (cdecl), native alignment.
 * All dates use JD = high + low; keep the fractional day separate for
 * precision. UT means UT1. Searches use closed UT1 intervals. Allow extra
 * archive coverage for light time, derivatives and eclipse searches.
 * Angles in degrees, speeds per day, distances in AU unless noted.
 *
 * Every call returns a status. err is optional (NULL, 0). Otherwise provide
 * err_len writable bytes. If err_len > 0 the UTF-8 message is NUL terminated,
 * truncated if necessary, empty on success. Use a separate buffer per call.
 * Non-null pointers must be aligned, live and valid for their stated sizes.
 * Outputs must be exclusive and disjoint from all other inputs and outputs.
 * On failure or NOT_FOUND outputs are unchanged except err and, on BUFFER,
 * count. No library memory is returned except the opaque handle. */
#define MALIK_EPH_ABI_VERSION 1
#define MALIK_OK              0
#define MALIK_NOT_FOUND       1
#define MALIK_INVALID        (-1)
#define MALIK_ARCHIVE        (-2)
#define MALIK_RANGE          (-3)
#define MALIK_BODY           (-4)
#define MALIK_COORDINATES    (-5)
#define MALIK_CONVERGENCE    (-6)
#define MALIK_IO             (-7)
#define MALIK_BUFFER         (-8)
#define MALIK_PANIC          (-9)

enum {
    MALIK_SUN = 0, MALIK_MOON = 1, MALIK_MERCURY = 2, MALIK_VENUS = 3,
    MALIK_MARS = 4, MALIK_JUPITER = 5, MALIK_SATURN = 6, MALIK_URANUS = 7,
    MALIK_NEPTUNE = 8, MALIK_PLUTO = 9, MALIK_MEAN_NODE = 10,
    MALIK_TRUE_NODE = 11, MALIK_MEAN_LILITH = 12, MALIK_OSCULATING_LILITH = 13,
    MALIK_EARTH = 14, /* no geocentric position */
    MALIK_CHIRON = 15, MALIK_PHOLUS = 16, MALIK_CERES = 17,
    MALIK_PALLAS = 18, MALIK_JUNO = 19, MALIK_VESTA = 20, MALIK_EMB = 100
};
enum { MALIK_TROPICAL = 0, MALIK_EQUATORIAL = 1, MALIK_ICRS = 2 };
enum {
    MALIK_AYA_FAGAN_BRADLEY = 0, MALIK_AYA_LAHIRI = 1, MALIK_AYA_RAMAN = 2,
    MALIK_AYA_KRISHNAMURTI = 3, MALIK_AYA_YUKTESHWAR = 4, MALIK_AYA_DE_LUCE = 5,
    MALIK_AYA_HIPPARCOS = 6, MALIK_AYA_GALACTIC_CENTER = 7, MALIK_AYA_TRUE_PUSHYA = 8,
    MALIK_AYA_J2000 = 9, MALIK_AYA_B1950 = 10, MALIK_AYA_USHA_SHASHI = 11
};
enum { MALIK_AUTO = 0, MALIK_GREGORIAN = 1, MALIK_JULIAN = 2 };
enum {
    MALIK_PLACIDUS = 'P', MALIK_KOCH = 'K', MALIK_PORPHYRY = 'O',
    MALIK_REGIOMONTANUS = 'R', MALIK_CAMPANUS = 'C', MALIK_EQUAL = 'E',
    MALIK_WHOLE_SIGN = 'W', MALIK_ALCABITIUS = 'B', MALIK_MORINUS = 'M',
    MALIK_TOPOCENTRIC = 'T'
};
enum {
    MALIK_OBSERVATIONAL = 0, MALIK_INTEGRATED = 1,
    MALIK_EXTRAPOLATED = 2, MALIK_ANALYTICAL = 3
};
enum { MALIK_RETROGRADE = 0, MALIK_DIRECT = 1 };
enum { MALIK_RISE = 0, MALIK_SET = 1, MALIK_UPPER_TRANSIT = 2, MALIK_LOWER_TRANSIT = 3 };
enum {
    MALIK_INVISIBLE = 0, MALIK_TOTAL = 1, MALIK_ANNULAR = 2, MALIK_HYBRID = 3,
    MALIK_PARTIAL = 4, MALIK_PENUMBRAL = 5
};

typedef struct MalikEphHandle MalikEphHandle;
typedef struct { double high, low; } MalikJd;
typedef struct {
    int32_t year; /* astronomical numbering, 0 = 1 BCE */
    uint32_t month, day;
    double day_fraction; /* [0,1) from midnight */
} MalikDate;

/* WGS84 geodetic coordinates, north and east positive, height in metres. */
typedef struct { double lat_deg, lon_deg, height_m; } MalikObserver;
typedef struct {
    int32_t disc_center, refraction; /* 0 or 1. Standard settings {0,1,1010,10} */
    double pressure_hpa, temperature_c;
} MalikHorizonOptions;
typedef struct {
    double lon_deg, lat_deg, distance_au; /* RA, Dec for equatorial frames */
    double lon_speed_deg_per_day, lat_speed_deg_per_day, dist_speed_au_per_day;
    int32_t quality;
} MalikPosition;
typedef struct {
    double true_obliquity_deg, mean_obliquity_deg;
    double nutation_longitude_deg, nutation_obliquity_deg;
} MalikObliquityNutation;
typedef struct { double lon_deg, lat_deg; } MalikDirection; /* or RA, Dec */
typedef struct {
    double cusps[12], cusp_speeds[12]; /* index 0 = house 1 */
    double asc, mc, armc, vertex, equasc;
    double asc_speed, mc_speed, armc_speed;
    int32_t polar_fallback;
} MalikHouses;
typedef struct { MalikJd jd; double longitude_deg; int32_t kind; } MalikStation;
typedef struct {
    MalikJd jd;
    double altitude_deg; /* unrefracted topocentric centre */
    int32_t kind;
} MalikHorizonEvent;
typedef struct {
    double x, y, d, l1, l2, mu, tan_f1, tan_f2; /* Earth radii, d and mu in degrees */
} MalikElements;
typedef struct {
    int32_t body, kind;
    MalikJd jd_max;
    double gamma, magnitude;
    double penumbral_magnitude, umbral_magnitude; /* NaN for solar eclipses */
    MalikElements elements;
} MalikEclipse;
typedef struct {
    MalikEclipse global;
    int32_t visible, kind; /* if invisible: kind=0, jd_max and altitude_deg are NaN */
    MalikJd jd_max;
    double magnitude, altitude_deg;
} MalikLocalEclipse;

/* Open copies bytes or reads NUL-terminated UTF-8 paths in priority order
 * (first matching pack wins). Release inputs after return. Readers may share
 * one handle across threads. Close once after all readers finish. NULL close
 * is a no-op. Never free a handle with the caller's allocator. */
int32_t malik_eph_open_bytes(const uint8_t *data, size_t len, MalikEphHandle **out,
                             char *err, size_t err_len);
int32_t malik_eph_open_paths(const char *const *paths, size_t count, MalikEphHandle **out,
                             char *err, size_t err_len);
int32_t malik_eph_close(MalikEphHandle *handle, char *err, size_t err_len);

int32_t malik_eph_calc_ut(const MalikEphHandle *h, int32_t body, MalikJd ut, int32_t frame,
                          MalikPosition *out, char *err, size_t err_len);
int32_t malik_eph_calc_tt(const MalikEphHandle *h, int32_t body, MalikJd tt, int32_t frame,
                          MalikPosition *out, char *err, size_t err_len);

/* Lookup by NUL-terminated UTF-8 IAU name (ASCII case insensitive).
 * Unknown names or HIP numbers return MALIK_NOT_FOUND. Stellar calculations
 * need EMB and Moon plus Sun for apparent frames. Quality is ANALYTICAL. */
int32_t malik_eph_star_hip(const char *name, uint32_t *hip, char *err, size_t err_len);
int32_t malik_eph_star_tt(const MalikEphHandle *h, uint32_t hip, MalikJd tt, int32_t frame,
                          MalikPosition *out, char *err, size_t err_len);
int32_t malik_eph_star_ut(const MalikEphHandle *h, uint32_t hip, MalikJd ut, int32_t frame,
                          MalikPosition *out, char *err, size_t err_len);

/* Subtract the offset (degrees in [0,360)) from the matching tropical longitude.
 * The mean TT function needs no archive. Apparent offsets require a handle
 * and include nutation. Stellar anchors also use apparent geocentric motion. */
int32_t malik_eph_mean_ayanamsa_tt(int32_t mode, MalikJd tt, double *out, char *err, size_t err_len);
int32_t malik_eph_ayanamsa_tt(const MalikEphHandle *h, int32_t mode, MalikJd tt, double *out,
                              char *err, size_t err_len);
int32_t malik_eph_ayanamsa_ut(const MalikEphHandle *h, int32_t mode, MalikJd ut, double *out,
                              char *err, size_t err_len);

/* The following eight functions need no archive. GAST and ARMC in degrees.
 * MALIK_AUTO switches calendars at 1582-10-15. No time-scale conversion. */
int32_t malik_eph_julday(MalikDate date, int32_t mode, MalikJd *out, char *err, size_t err_len);
int32_t malik_eph_revjul(MalikJd jd, int32_t mode, MalikDate *out, char *err, size_t err_len);
int32_t malik_eph_sidereal_time(MalikJd ut, double *gast_deg, char *err, size_t err_len);
int32_t malik_eph_obliquity_nutation_ut(MalikJd ut, MalikObliquityNutation *out,
                                        char *err, size_t err_len);
int32_t malik_eph_obliquity_nutation_tt(MalikJd tt, MalikObliquityNutation *out,
                                        char *err, size_t err_len);
/* Rotation about the equinox axis. angle_deg = +obliquity converts equatorial to
 * ecliptic coordinates, -obliquity converts ecliptic to equatorial. */
int32_t malik_eph_cotrans(double lon_deg, double lat_deg, double angle_deg,
                          MalikDirection *out, char *err, size_t err_len);
int32_t malik_eph_houses(MalikJd ut, double lat_deg, double lon_deg, int32_t system,
                         MalikHouses *out, char *err, size_t err_len);
int32_t malik_eph_houses_armc(double armc_deg, double lat_deg, double true_obliquity_deg,
                              int32_t system, MalikHouses *out, char *err, size_t err_len);

/* First tropical crossing in either direction. MALIK_NOT_FOUND if absent. */
int32_t malik_eph_solcross_ut(const MalikEphHandle *h, double target_deg,
                              MalikJd start, MalikJd end, MalikJd *out, char *err, size_t err_len);
int32_t malik_eph_mooncross_ut(const MalikEphHandle *h, double target_deg,
                               MalikJd start, MalikJd end, MalikJd *out, char *err, size_t err_len);
int32_t malik_eph_longitude_crossing(const MalikEphHandle *h, int32_t body, double target_deg,
                                     MalikJd start, MalikJd end, MalikJd *out, char *err, size_t err_len);

/* Lists: count is required. Pass out=NULL and capacity=0 for a size query
 * (MALIK_OK). Then supply capacity elements. MALIK_BUFFER reports the required
 * count without a partial write. Empty lists succeed with count=0. */
int32_t malik_eph_stations(const MalikEphHandle *h, int32_t body, MalikJd start, MalikJd end,
                           MalikStation *out, size_t capacity, size_t *count, char *err, size_t err_len);
int32_t malik_eph_rise_set_transit(const MalikEphHandle *h, int32_t body, MalikJd start, MalikJd end,
                                  MalikObserver site, MalikHorizonOptions options,
                                  MalikHorizonEvent *out, size_t capacity, size_t *count,
                                  char *err, size_t err_len);
int32_t malik_eph_solar_eclipses(const MalikEphHandle *h, MalikJd start, MalikJd end,
                                 MalikEclipse *out, size_t capacity, size_t *count, char *err, size_t err_len);
int32_t malik_eph_lunar_eclipses(const MalikEphHandle *h, MalikJd start, MalikJd end,
                                 MalikEclipse *out, size_t capacity, size_t *count, char *err, size_t err_len);

/* MALIK_NOT_FOUND if no global maximum within one day of jd_near. */
int32_t malik_eph_local_eclipse(const MalikEphHandle *h, MalikJd jd_near, MalikObserver site,
                                MalikLocalEclipse *out, char *err, size_t err_len);

#ifdef __cplusplus
}
#endif
#endif
