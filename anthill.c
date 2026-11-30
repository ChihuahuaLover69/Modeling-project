/*
 * anthill.c — Ant colony simulation
 *
 * Each iteration = 10 minutes of simulated time.
 * The day/night cycle and the seasons affect the temperature.
 * Temperature modifies metabolism (MTE: Metabolic Theory of Ecology).
 * Inspired by: Guo Xiaohui (2014), ETSU.
 *
 * Ant types:
 *   - Queen (1)
 *   - Workers (active 60% + inactive 40%)
 *   - Larvae (young, do not work, become workers after LARVA_DEV_TICKS)
 *
 * Build: gcc -o anthill anthill.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================
 *  CONFIGURATION CONSTANTS
 * ========================================================= */

/* Time */
#define TICKS_PER_HOUR      6        /* 6 iterations = 1 hour */
#define HOURS_PER_DAY       24
#define TICKS_PER_DAY       (TICKS_PER_HOUR * HOURS_PER_DAY)   /* 144 */
#define DAYS_PER_MONTH      30
#define TICKS_PER_MONTH     (TICKS_PER_DAY * DAYS_PER_MONTH)
#define MAX_TICKS           (TICKS_PER_MONTH * 12)  /* 1 year */

/* Larva development: 21 days = 3 weeks (biologically reasonable value) */
#define LARVA_DEV_TICKS     (21 * TICKS_PER_DAY)

/* Base temperature per month (°C, northern hemisphere, temperate zone) */
static double MONTH_TEMP_BASE[12] = {
     2.0,  3.0,  7.0, 13.0, 18.0, 23.0,
    26.0, 25.0, 20.0, 14.0,  7.0,  3.0
};

/* Diurnal amplitude (max-min difference during the day) */
#define TEMP_DIURNAL_AMP    8.0

/* Reference temperature of the model (20 °C in Kelvin) */
#define T0_CELSIUS          20.0
#define CELSIUS_TO_K        273.15
#define T0_K                (T0_CELSIUS + CELSIUS_TO_K)

/* Parameters of the MTE equation (Metabolic Theory of Ecology):
 *   metabolic_factor = exp(E_over_k * Tc / (T * T0))
 *   Ei/k ≈ 0.65 eV / 8.617e-5 eV/K  ≈ 7542 K
 * This factor INCREASES with temperature (more heat → more metabolism).
 *
 * To model the fact that COLD also increases consumption (thermoregulation),
 * we use an additional cold factor that is high when the temperature is low:
 *   cold_factor = 1 + max(0, (T_ref - T_actual) / T_ref) * COLD_STRESS_SCALE
 */
#define E_OVER_K            7542.0   /* Ei/k in Kelvin */
#define COLD_STRESS_SCALE      2.0   /* maximum cold-stress multiplier */

/* Base energy (in "eu" units):
 * Scaled for 10-min ticks.
 * Based on the thesis (per-minute values × 10 for the /10-min tick).
 */
#define WORKER_METAB_REST        5.0    /* eu/tick under standard conditions (20°C) */
#define WORKER_METAB_INACTIVE    2.0    /* inactive workers (40%) */
#define LARVA_METAB_BASE         3.0    /* eu/tick */
#define LARVA_METAB_GROWTH       8.0    /* extra eu/tick for growth */
#define QUEEN_METAB_BASE        30.0    /* eu/tick */
#define QUEEN_METAB_REPRO     1500.0    /* eu/tick when laying larvae (cost per egg) */

/* Rate at which the queen accumulates her reproductive reserve (fat body) when
 * the colony is in surplus and she is satiated.
 * Derived from the paper (Guo Xiaohui 2014, Appendix C, table 6):
 *   m_queen_repro = 960×10⁻⁴ J/min = 960 eu/min.
 * The code operates in 10-min ticks, so:
 *   960 eu/min × 10 min/tick = 9600 eu/tick.
 * This flow happens BEFORE laying: the queen invests it in fattening her fat body,
 * not directly in the egg. The egg is "charged" afterwards with LARVA_ENERGY_INIT. */
#define QUEEN_REPRO_STORAGE_PER_TICK  9600.0   /* eu/tick accumulated into the fat body */

/* Initial energy (paper: units × 10^-4 J) */
#define WORKER_ENERGY_INIT    38000.0
#define LARVA_ENERGY_INIT     15200.0
#define QUEEN_ENERGY_INIT    380000.0

/* Hunger thresholds */
#define WORKER_HUNGER_THRESHOLD   8000.0
#define LARVA_HUNGER_THRESHOLD    5000.0
#define QUEEN_HUNGER_THRESHOLD   80000.0

/* Starvation death thresholds */
#define WORKER_DEATH_ENERGY      1000.0
#define LARVA_DEATH_ENERGY        500.0   /* larvae die if they fall below this */
#define QUEEN_DEATH_ENERGY      10000.0

/* Natural (age-controlled) death of workers (Guo Xiaohui 2014, eq. 5-6;
 * Calabi & Porter 1989): a worker's lifespan follows a Normal distribution.
 * The paper reports expected longevity = 190080 STEPS, where 1 step = 1 minute
 * (~4.4 months). Our tick = 10 minutes, so we convert:
 *   mean = 190080 / 10 = 19008 ticks (~132 days ≈ 4.4 months)
 *   sd   = 20000 / 10 = 2000 ticks
 * Death is modeled by the cumulative function F_death(age) = Phi((age - mu)/sigma):
 * when a worker gets older than the expected longevity, its death probability
 * grows sharply. */
#define WORKER_LONGEVITY_MEAN     19008.0   /* expected lifespan in ticks (~132 days) */
#define WORKER_LONGEVITY_SD        2000.0   /* std dev of lifespan in ticks */

/* Larva malnutrition:
 * If energy falls below LARVA_MALNOURISH_THRESHOLD, the larva is malnourished
 * and accumulates delay ticks that slow its development.
 * Each malnourished tick adds LARVA_DELAY_FACTOR extra development ticks.
 */
#define LARVA_MALNOURISH_THRESHOLD  (LARVA_HUNGER_THRESHOLD * 0.7)
#define LARVA_DELAY_FACTOR           2    /* 1 hungry tick = 2 delay ticks */

/* Emergency cannibalism:
 * If the worker death rate in the last time window exceeds
 * WORKER_DEATH_RATE_THRESHOLD (deaths/tick), the colony sacrifices larvae
 * to add them to the food reserve.
 * EMERGENCY_WINDOW_TICKS: window in ticks for counting deaths (~12 hours).
 */
#define WORKER_DEATH_RATE_THRESHOLD  0.5   /* avg deaths/tick = crisis */
#define EMERGENCY_WINDOW_TICKS       72    /* 12 hours */

/*
 * Food — foraging: each active worker brings FOOD_PER_WORKER_FORAGE units/tick.
 *
 * The original value of 0.003 was too low: it produced a DEFICIT even in summer
 * because (a) foraging is daytime-only (13h/24h) while metabolism runs 24/7, and
 * (b) the original estimate omitted the queen (30) and larvae (11 each) from the
 * consumption side. With 0.003 the colony ran at food=0 all year and could never
 * bank a winter reserve — the opposite of the paper's "store fat for winter"
 * strategy (workers' fats / seeds, Risch & Carroll 1986).
 *
 * Calibration with 200 workers (120 active) and 20 larvae:
 *   Summer (avail 1.0): full-day intake ≈ 120·R·4400·13/24, consumption ≈ 1010 eu/tick
 *   R = 0.006 -> intake ≈ 1716  ->  surplus ≈ +706 eu/tick  (banks winter reserve)
 *   Winter (avail 0.1): intake ≈ 120·0.006·0.1·1.5·4400·13/24 ≈ 257 -> deficit
 *   (correct: the colony lives off the summer buffer through winter).
 */
#define FOOD_ENERGY_PER_UNIT    4400.0   /* eu per food unit */
#define FOOD_PER_WORKER_FORAGE  0.006    /* units brought per tick per active worker */

/* Base food availability per month (factor 0..1) */
static double MONTH_FOOD_AVAIL[12] = {
    0.10, 0.12, 0.25, 0.55, 0.80, 1.00,
    0.95, 0.90, 0.70, 0.45, 0.20, 0.12
};

/* Food reserve threshold to decide the colony's nutritional state.
 *
 * It is NOT an absolute value: it is derived from the colony's actual consumption
 * (see colony_daily_consumption()). A colony is in crisis when its reserves last
 * less than half a day of consumption, and "low on food" when they last less than
 * a full day.
 *
 * Rationale: the ant literature (Hölldobler & Wilson 1990; Metabolic Theory of
 * Ecology, Brown et al. 2004) describes egg-laying regulation as a function of the
 * nutritional state relative to colony consumption, not an absolute threshold of
 * stored grams. Maintenance cost grows linearly with population, so the crisis
 * threshold must scale with total metabolic demand.
 */

/* Inactive fraction */
#define INACTIVE_FRACTION       0.40

/* Maximum capacity of workers */
#define MAX_WORKERS            2000
#define MAX_LARVAE             500
static int INITIAL_WORKERS = 200;   /* editable from the menu */
static int INITIAL_LARVAE  = 20;

/* Active profile identifiers (for the analysis CSV):
 *   temp: 1=TEMPERATE 2=TROPICAL 3=ARID 4=WINTERY 0=default/manual
 *   food: 1=STANDARD 2=ABUNDANT 3=SCARCE 0=default/manual */
static int temp_profile_id = 1;
static int food_profile_id = 1;

/* Base probability that the queen lays a larva per tick
 * (reduced in winter and with low food) */
#define QUEEN_LAY_BASE_PROB     0.05

/* Fraction of a dead worker's body that goes to the food reserve */
#define CANNIBAL_ENERGY_FRAC    0.50

/* =========================================================
 *  SCENARIO CONFIGURATION (interactive interface)
 * ========================================================= */

typedef struct {
    double month_temp[12];
    double month_food[12];
    int    initial_workers;
    int    initial_larvae;
    int    max_ticks;
    int    print_interval;
} Config;

/* Predefined temperature profiles (°C, monthly mean) */
static const double PROF_TEMP_TEMPLADO[12] = {
     2.0,  3.0,  7.0, 13.0, 18.0, 23.0,
    26.0, 25.0, 20.0, 14.0,  7.0,  3.0
};
static const double PROF_TEMP_TROPICAL[12] = {
    24.0, 24.0, 25.0, 26.0, 27.0, 28.0,
    28.0, 28.0, 27.0, 26.0, 25.0, 24.0
};
static const double PROF_TEMP_ARIDO[12] = {
    15.0, 17.0, 20.0, 24.0, 29.0, 34.0,
    36.0, 35.0, 31.0, 26.0, 20.0, 16.0
};
static const double PROF_TEMP_INVERNAL[12] = {
    -8.0, -6.0, -2.0,  4.0, 10.0, 14.0,
    17.0, 16.0, 11.0,  5.0, -1.0, -6.0
};

/* Predefined food availability profiles (factor 0..1) */
static const double PROF_FOOD_ESTANDAR[12] = {
    0.10, 0.12, 0.25, 0.55, 0.80, 1.00,
    0.95, 0.90, 0.70, 0.45, 0.20, 0.12
};
static const double PROF_FOOD_ABUNDANTE[12] = {
    0.60, 0.65, 0.70, 0.80, 0.90, 1.00,
    1.00, 1.00, 0.90, 0.80, 0.70, 0.60
};
static const double PROF_FOOD_ESCASA[12] = {
    0.05, 0.06, 0.10, 0.25, 0.40, 0.55,
    0.50, 0.45, 0.30, 0.15, 0.08, 0.05
};

/* =========================================================
 *  DATA STRUCTURES
 * ========================================================= */

typedef struct {
    double energy;
    int    age_ticks;        /* age in ticks */
    int    alive;
} Worker;

typedef struct {
    double energy;
    int    age_ticks;        /* chronological time since birth */
    int    dev_delay;        /* delay ticks accumulated from malnutrition */
    int    alive;
} Larva;

typedef struct {
    double energy;
    int    alive;
    /* Reproductive reserve ("fat body") in eu: the queen's accumulated body fat
     * destined EXCLUSIVELY to producing eggs, separate from her maintenance energy
     * (Guo Xiaohui 2014: "energy storage for reproduction").
     * It fills when the colony is in surplus and the queen is satiated;
     * it is spent when laying each egg. The queen only lays if she has enough
     * reserve, so she stops reproducing in adverse conditions while still alive. */
    double repro_reserve;
} Queen;

typedef struct {
    /* Population */
    Queen   queen;
    Worker  workers[MAX_WORKERS];
    int     n_workers;
    Larva   larvae[MAX_LARVAE];
    int     n_larvae;

    /* Resources */
    double food_storage;    /* energy stored in the nest */

    /* Worker death tracking for emergency cannibalism */
    int    worker_deaths_window;   /* deaths accumulated in the current window */
    long   window_start_tick;      /* tick when the window started */

    /* Time */
    long   tick;            /* current iteration */
} Colony;

/* =========================================================
 *  TEMPERATURE FUNCTIONS
 * ========================================================= */

/* Air temperature at a given tick (day of year + hour) */
static double air_temperature(long tick)
{
    int day_of_year = (int)(tick / TICKS_PER_DAY) % 365;
    int month       = (day_of_year * 12) / 365;
    if (month < 0)  month = 0;
    if (month > 11) month = 11;

    /* Variation between months: smooth cosine interpolation */
    double month_f  = (double)(day_of_year * 12) / 365.0;
    int    m0       = (int)month_f % 12;
    int    m1       = (m0 + 1) % 12;
    double frac     = month_f - floor(month_f);
    double base_temp = MONTH_TEMP_BASE[m0] * (1.0 - frac) + MONTH_TEMP_BASE[m1] * frac;

    /* Diurnal cycle: peak at 14h, minimum at 4h */
    int tick_in_day  = (int)(tick % TICKS_PER_DAY);
    double hour      = (double)tick_in_day / TICKS_PER_HOUR;
    double diurnal   = TEMP_DIURNAL_AMP * sin((hour - 4.0) * M_PI / 20.0);
    if (hour < 4.0 || hour > 24.0) diurnal = 0.0; /* simplification of cold night */

    return base_temp + diurnal;
}

/* Nest temperature ≈ soil temperature (Zheng et al. 1993) */
static double nest_temperature(long tick)
{
    return 0.89 * air_temperature(tick) + 2.31;
}

/* Total metabolic factor by temperature.
 *
 * MTE component (Metabolic Theory of Ecology):
 *   mte = exp(E/k * Tc / (T * T0))  where Tc = T - T0
 *   → > 1 when warm (higher metabolism), < 1 when cold.
 *
 * Cold-stress component (endogenous thermoregulation cost):
 *   cold = 1 + max(0, (T0 - T_actual) / T0) * COLD_STRESS_SCALE
 *   → models that in the cold ants need more energy to maintain their vital
 *     processes, as the statement indicates.
 *
 * The final factor combines both effects: ants consume more in extreme heat (MTE)
 * AND in extreme cold (cold stress), with a minimum around 20°C.
 */
static double metabolic_factor(double temp_celsius)
{
    double T  = temp_celsius + CELSIUS_TO_K;
    double Tc = T - T0_K;

    /* MTE: metabolism increases with temperature */
    double exponent = E_OVER_K * Tc / (T * T0_K);
    if (exponent >  3.0) exponent =  3.0;
    if (exponent < -3.0) exponent = -3.0;
    double mte = exp(exponent);

    /* Cold: when temperature drops below T0, the cost increases */
    double cold_stress = 0.0;
    if (temp_celsius < T0_CELSIUS) {
        cold_stress = ((T0_CELSIUS - temp_celsius) / T0_CELSIUS) * COLD_STRESS_SCALE;
    }
    double cold = 1.0 + cold_stress;

    /* Combined: in summer the MTE dominates, in winter the cold stress dominates */
    return mte * cold;
}

/* =========================================================
 *  UTILITIES
 * ========================================================= */

static int month_of_tick(long tick)
{
    int day = (int)(tick / TICKS_PER_DAY) % 365;
    return (day * 12) / 365;
}

static int is_winter(int month)
{
    /* Winter months: December(11), January(0), February(1) */
    return (month == 11 || month == 0 || month == 1);
}

static int is_daytime(long tick)
{
    int tick_in_day = (int)(tick % TICKS_PER_DAY);
    double hour     = (double)tick_in_day / TICKS_PER_HOUR;
    return (hour >= 7.0 && hour < 20.0);
}

/* Number of active workers (60%) */
static int count_active_workers(const Colony *c)
{
    int alive = 0;
    for (int i = 0; i < c->n_workers; i++)
        if (c->workers[i].alive) alive++;
    return (int)round(alive * (1.0 - INACTIVE_FRACTION));
}

static int count_alive_workers(const Colony *c)
{
    int alive = 0;
    for (int i = 0; i < c->n_workers; i++)
        if (c->workers[i].alive) alive++;
    return alive;
}

static int count_alive_larvae(const Colony *c)
{
    int alive = 0;
    for (int i = 0; i < c->n_larvae; i++)
        if (c->larvae[i].alive) alive++;
    return alive;
}

static int total_population(const Colony *c)
{
    return count_alive_workers(c) + count_alive_larvae(c) + (c->queen.alive ? 1 : 0);
}

/* =========================================================
 *  INITIALIZATION
 * ========================================================= */

static void colony_init(Colony *c)
{
    memset(c, 0, sizeof(Colony));

    c->queen.energy = QUEEN_ENERGY_INIT;
    c->queen.alive  = 1;
    /* Initial reproductive reserve: starts empty; the queen must fatten her fat
     * body before laying her first egg (faithful to the paper). */
    c->queen.repro_reserve = 0.0;

    c->n_workers = INITIAL_WORKERS;
    for (int i = 0; i < INITIAL_WORKERS; i++) {
        c->workers[i].energy    = WORKER_ENERGY_INIT;
        c->workers[i].age_ticks = rand() % (TICKS_PER_DAY * 60); /* random initial age */
        c->workers[i].alive     = 1;
    }

    c->n_larvae = INITIAL_LARVAE;
    for (int i = 0; i < INITIAL_LARVAE; i++) {
        c->larvae[i].energy    = LARVA_ENERGY_INIT;
        c->larvae[i].age_ticks = rand() % (LARVA_DEV_TICKS / 2);
        c->larvae[i].alive     = 1;
    }

    /* Initial food reserve: ~35 mg equivalent according to the paper */
    c->food_storage = 35.0 * FOOD_ENERGY_PER_UNIT;

    c->worker_deaths_window = 0;
    c->window_start_tick    = 0;
    c->tick = 0;
}

/* =========================================================
 *  FOOD FORAGING
 *  Only active workers during the day gather food.
 * ========================================================= */

static void forage(Colony *c, double food_avail_factor, double mfactor)
{
    if (!is_daytime(c->tick)) return;  /* they do not go out at night */

    int active = count_active_workers(c);
    /* Each active worker brings food proportional to availability and temperature */
    double gathered = active * FOOD_PER_WORKER_FORAGE * food_avail_factor * mfactor;
    c->food_storage += gathered * FOOD_ENERGY_PER_UNIT;
}

/* =========================================================
 *  METABOLISM AND FEEDING
 * ========================================================= */

/* Distributes food to whoever needs it. Priority: queen > larvae > workers */
static void feed_colony(Colony *c, double nest_mfactor)
{
    /* — Queen — */
    if (c->queen.alive && c->queen.energy < QUEEN_HUNGER_THRESHOLD) {
        double need = QUEEN_HUNGER_THRESHOLD - c->queen.energy;
        double avail = fmin(need, c->food_storage);
        c->queen.energy   += avail;
        c->food_storage   -= avail;
    }

    /* — Larvae — */
    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;
        if (c->larvae[i].energy < LARVA_HUNGER_THRESHOLD) {
            double need  = LARVA_HUNGER_THRESHOLD - c->larvae[i].energy;
            double avail = fmin(need, c->food_storage);
            c->larvae[i].energy += avail;
            c->food_storage     -= avail;
            if (c->food_storage < 0) c->food_storage = 0;
        }
    }

    /* — Workers (only the hungry ones) — */
    for (int i = 0; i < c->n_workers; i++) {
        if (!c->workers[i].alive) continue;
        if (c->workers[i].energy < WORKER_HUNGER_THRESHOLD) {
            double need  = WORKER_HUNGER_THRESHOLD - c->workers[i].energy;
            double avail = fmin(need, c->food_storage);
            c->workers[i].energy += avail;
            c->food_storage      -= avail;
            if (c->food_storage < 0) c->food_storage = 0;
        }
    }
    (void)nest_mfactor; /* reserved for future extensions */
}

/* Applies basal metabolism to each individual */
static void metabolize(Colony *c, double nest_mfactor, double air_mfactor)
{
    /* Active workers (60%): resting metabolism + some locomotion */
    /* Inactive workers (40%): reduced resting metabolism only */
    int active_count   = count_active_workers(c);
    int processed_active = 0;

    for (int i = 0; i < c->n_workers; i++) {
        if (!c->workers[i].alive) continue;
        c->workers[i].age_ticks++;

        double base_cost;
        if (processed_active < active_count) {
            /* Active worker: full metabolism */
            base_cost = WORKER_METAB_REST * nest_mfactor;
            processed_active++;
        } else {
            /* Inactive worker: reduced consumption */
            base_cost = WORKER_METAB_INACTIVE * nest_mfactor;
        }
        c->workers[i].energy -= base_cost;
    }

    /* Larvae: basal metabolism + growth
     * If the larva is malnourished, it accumulates dev_delay (lost development time). */
    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;
        c->larvae[i].age_ticks++;
        double larva_cost = (LARVA_METAB_BASE + LARVA_METAB_GROWTH) * nest_mfactor;
        c->larvae[i].energy -= larva_cost;

        /* Malnutrition: if energy falls below the threshold, penalize development */
        if (c->larvae[i].energy < LARVA_MALNOURISH_THRESHOLD) {
            c->larvae[i].dev_delay += LARVA_DELAY_FACTOR;
        }
    }

    /* Queen: base metabolism (reproduction cost is added in queen_reproduce) */
    if (c->queen.alive) {
        c->queen.energy -= QUEEN_METAB_BASE * nest_mfactor;
    }

    (void)air_mfactor;
}

/* Cumulative distribution function of the standard normal distribution,
 * implemented with erf() (C99). Used to model age-controlled death. */
static double normal_cdf(double x)
{
    return 0.5 * (1.0 + erf(x / sqrt(2.0)));
}

/* =========================================================
 *  NATURAL (AGE-CONTROLLED) DEATHS
 *  Workers die of old age with probability equal to the cumulative
 *  longevity distribution (Guo Xiaohui 2014, eq. 6). The queen is exempt:
 *  a colony's queen is the longest-lived individual and dies only of starvation
 *  in this model (consistent with the paper, which models only worker aging).
 * ========================================================= */

static void natural_deaths(Colony *c)
{
    for (int i = 0; i < c->n_workers; i++) {
        if (!c->workers[i].alive) continue;

        /* Death probability = P(age exceeds this worker's age) under the lifespan
         * distribution N(mu, sigma). */
        double z = (c->workers[i].age_ticks - WORKER_LONGEVITY_MEAN) / WORKER_LONGEVITY_SD;
        double p = normal_cdf(z);

        double r = (double)rand() / RAND_MAX;
        if (r < p) {
            /* The worker dies of old age. Its body does NOT go to the reserve
             * (unlike starvation cannibalism): old corpses are removed. */
            c->workers[i].alive = 0;
        }
    }
}

/* =========================================================
 *  STARVATION DEATHS
 * ========================================================= */

static void starvation_deaths(Colony *c)
{
    /* Workers starve; their body contributes food (cannibalism).
     * We count the deaths for the crisis detector. */
    for (int i = 0; i < c->n_workers; i++) {
        if (!c->workers[i].alive) continue;
        if (c->workers[i].energy <= WORKER_DEATH_ENERGY) {
            c->workers[i].alive = 0;
            c->food_storage += CANNIBAL_ENERGY_FRAC * WORKER_ENERGY_INIT;
            c->worker_deaths_window++;
        }
    }

    /* Larvae starve if their energy falls below LARVA_DEATH_ENERGY.
     * Their body is also added to the reserve. */
    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;
        if (c->larvae[i].energy <= LARVA_DEATH_ENERGY) {
            c->larvae[i].alive = 0;
            c->food_storage += CANNIBAL_ENERGY_FRAC * LARVA_ENERGY_INIT;
        }
    }

    /* Queen: if she dies, the simulation ends in the main loop */
    if (c->queen.alive && c->queen.energy <= QUEEN_DEATH_ENERGY) {
        c->queen.alive = 0;
    }
}

/* =========================================================
 *  EMERGENCY CANNIBALISM
 *  If workers die at a high rate (mass starvation crisis),
 *  the colony sacrifices larvae to recover energy for the reserve.
 * ========================================================= */

static void emergency_cannibalism(Colony *c)
{
    /* Renew the counting window if EMERGENCY_WINDOW_TICKS have passed */
    if (c->tick - c->window_start_tick >= EMERGENCY_WINDOW_TICKS) {
        double elapsed = (double)(c->tick - c->window_start_tick);
        double death_rate = (elapsed > 0)
            ? (double)c->worker_deaths_window / elapsed
            : 0.0;

        if (death_rate >= WORKER_DEATH_RATE_THRESHOLD) {
            /* Crisis detected: sacrifice all living larvae */
            int sacrificed = 0;
            for (int i = 0; i < c->n_larvae; i++) {
                if (!c->larvae[i].alive) continue;
                c->larvae[i].alive = 0;
                c->food_storage += CANNIBAL_ENERGY_FRAC * LARVA_ENERGY_INIT;
                sacrificed++;
            }
            if (sacrificed > 0) {
                /* Event message on stderr so it does not mix with the table */
                fprintf(stderr,
                    "[DAY %ld] EMERGENCY: death rate=%.2f/tick — "
                    "%d larvae sacrificed (food recovered: %.0f eu)\n",
                    c->tick / TICKS_PER_DAY,
                    death_rate, sacrificed,
                    sacrificed * CANNIBAL_ENERGY_FRAC * LARVA_ENERGY_INIT);
            }
        }

        /* Reset window */
        c->worker_deaths_window = 0;
        c->window_start_tick    = c->tick;
    }
}

/* =========================================================
 *  LARVA DEVELOPMENT → WORKERS
 * ========================================================= */

static void larva_development(Colony *c, double nest_mfactor)
{
    /* Base development time adjusted by temperature (MTE):
     * more heat → faster development; more cold → slower. */
    double dev_ticks_base = LARVA_DEV_TICKS / nest_mfactor;
    if (dev_ticks_base < LARVA_DEV_TICKS * 0.5) dev_ticks_base = LARVA_DEV_TICKS * 0.5;
    if (dev_ticks_base > LARVA_DEV_TICKS * 2.0) dev_ticks_base = LARVA_DEV_TICKS * 2.0;

    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;

        /* Effective development time = base + malnutrition penalty.
         * dev_delay accumulates in metabolize() when the larva has low energy. */
        int dev_ticks_effective = (int)dev_ticks_base + c->larvae[i].dev_delay;

        if (c->larvae[i].age_ticks >= dev_ticks_effective) {
            /* The larva becomes a worker */
            c->larvae[i].alive = 0;
            if (c->n_workers < MAX_WORKERS) {
                c->workers[c->n_workers].energy    = WORKER_ENERGY_INIT;
                c->workers[c->n_workers].age_ticks = 0;
                c->workers[c->n_workers].alive      = 1;
                c->n_workers++;
            }
        }
    }
}

/* Total energy consumption of the colony (eu/tick) under the given metabolic factor.
 * Matches exactly what metabolize() deducts:
 *   active workers  : WORKER_METAB_REST     * nest_mfactor
 *   inactive workers: WORKER_METAB_INACTIVE * nest_mfactor
 *   larvae          : (LARVA_METAB_BASE + LARVA_METAB_GROWTH) * nest_mfactor
 *   queen           : QUEEN_METAB_BASE      * nest_mfactor
 */
static double colony_consumption_per_tick(const Colony *c, double nest_mfactor)
{
    int alive_workers = count_alive_workers(c);
    int active        = count_active_workers(c);
    int inactive      = alive_workers - active;
    if (inactive < 0) inactive = 0;

    double workers_cost =
        active   * WORKER_METAB_REST     * nest_mfactor +
        inactive * WORKER_METAB_INACTIVE * nest_mfactor;

    int n_larvae = count_alive_larvae(c);
    double larvae_cost =
        n_larvae * (LARVA_METAB_BASE + LARVA_METAB_GROWTH) * nest_mfactor;

    double queen_cost =
        (c->queen.alive ? 1 : 0) * QUEEN_METAB_BASE * nest_mfactor;

    return workers_cost + larvae_cost + queen_cost;
}

/* Estimated daily consumption of the colony (eu/day). */
static double colony_daily_consumption(const Colony *c, double nest_mfactor)
{
    return colony_consumption_per_tick(c, nest_mfactor) * TICKS_PER_DAY;
}

/* Accumulates the queen's reproductive reserve (fat body).
 *
 * Two combined mechanisms, both anchored to Guo Xiaohui (2014):
 *
 * OPTION 1 — CONTINUOUS fattening (faithful to the paper):
 *   In the paper the queen's reproductive energy storage is part of her CONTINUOUS
 *   metabolism (eq. 12: m_queen_total = m_rest + m_repro), proportional to her mass
 *   and temperature — it is NOT switched off by a hard gate. So here the fat body
 *   accumulates every tick at rate m_queen_repro × nest_mfactor as long as the queen
 *   is alive, regardless of the colony's reserve state.
 *
 * OPTION 2 — SMOOTH (non-binary) reserve modulation:
 *   Instead of a hard stepwise cutoff (which, combined with natural death, made the
 *   colony unable to replace its dying workers and caused a jump to ~65% extinction),
 *   the fattening rate is ATTENUATED SMOOTHLY by the colony's reserve buffer, with a
 *   floor that is never zero. The queen still fattens (and can replace workers) even
 *   in lean times, just more slowly:
 *
 *     factor = FLOOR + (1 - FLOOR) * smooth(reserve_days / REF_DAYS)
 *
 *   where smooth(x) = x for x in [0,1], clamped to [0,1]. FLOOR = 0.2 keeps a
 *   minimum reproduction flow so the colony can rebuild. REF_DAYS = 1.0 day is the
 *   "comfortable buffer" scale (consistent with the paper's food-storage saturation
 *   threshold ~20-30 units).
 *
 *   ·  reserve_days >= 1.0  ->  factor = 1.0   (full fattening)
 *   ·  reserve_days -> 0.0  ->  factor = FLOOR (still fattens, but slower)
 *
 * The physical surplus still bounds the total (no energy is invented). */
static void queen_accumulate_repro_reserve(Colony *c, double nest_mfactor)
{
    if (!c->queen.alive) return;

    /* Minimum reproduction flow so the colony can replace aging workers. */
    const double FLOOR    = 0.20;
    const double REF_DAYS = 1.0;

    /* Smooth reserve factor: 1.0 at >= REF_DAYS, decays linearly to FLOOR at 0. */
    double daily        = colony_daily_consumption(c, nest_mfactor);
    double reserve_days = (daily > 0) ? (c->food_storage / daily) : 0.0;

    double ratio = reserve_days / REF_DAYS;
    if (ratio > 1.0) ratio = 1.0;
    if (ratio < 0.0) ratio = 0.0;

    double factor = FLOOR + (1.0 - FLOOR) * ratio;   /* in [FLOOR, 1.0], never zero */

    /* Continuous accumulation rate (paper's m_queen_repro, modulated by temperature
     * and by the smooth reserve factor). */
    double storage = QUEEN_REPRO_STORAGE_PER_TICK * nest_mfactor * factor;

    /* Physical bound: cannot fatten more than the available food (minus this tick's
     * consumption). This never fully blocks fattening — it only caps the rate. */
    double per_tick = colony_consumption_per_tick(c, nest_mfactor);
    double available = c->food_storage - per_tick;
    if (available < 0.0) available = 0.0;
    if (storage > available) storage = available;

    c->queen.repro_reserve += storage;
    /* Fat is built from the stored food. */
    c->food_storage -= storage;
}

/* =========================================================
 *  QUEEN REPRODUCTION
 * ========================================================= */

static void queen_reproduce(Colony *c, double nest_mfactor, int month)
{
    if (!c->queen.alive) return;

    /* The queen can only lay if she has ACCUMULATED enough reproductive reserve
     * (fat body) in queen_accumulate_repro_reserve(). The cost of an egg is the
     * initial energy each larva requires (LARVA_ENERGY_INIT = 15200 eu, equal to
     * the paper: 15200×10⁻⁴ J per immature).
     *
     * This is what avoids the "suicidal peak": in adverse conditions the queen stops
     * fattening her fat body (no food surplus and/or not satiated), so her reserve
     * is depleted and she stops laying — without wasting the colony's survival
     * reserves. */
    double egg_cost = LARVA_ENERGY_INIT;
    if (c->queen.repro_reserve < egg_cost) return;   /* not enough accumulated fat */

    /* The queen lays a larva if there is space */
    if (count_alive_larvae(c) >= MAX_LARVAE) return;

    /* The queen must still be alive to lay (maintenance energy above the death
     * threshold). The living cost was already covered in metabolize(); here we only
     * deduct the accumulated reproductive reserve. */
    if (c->queen.energy <= QUEEN_DEATH_ENERGY) return;

    /* Laying probability modulated by season and temperature.
     * In spring/summer the queen is more prolific (warm nest_mfactor); in winter
     * she reduces her fecundity (Guo Xiaohui 2014: lower birth rate in the cold). */
    double prob = QUEEN_LAY_BASE_PROB;

    if (is_winter(month)) prob *= 0.20;

    /* In warmer temperatures (mte > 1) the queen is more prolific */
    prob *= fmin(nest_mfactor, 2.0);

    /* Stochastic decision */
    double r = (double)rand() / RAND_MAX;
    if (r > prob) return;

    /* Lays the egg: deducts the accumulated fat and generates the larva. */
    c->queen.repro_reserve -= egg_cost;

    /* Find a free slot for the larva */
    for (int i = 0; i < MAX_LARVAE; i++) {
        if (!c->larvae[i].alive) {
            c->larvae[i].energy    = LARVA_ENERGY_INIT;
            c->larvae[i].age_ticks = 0;
            c->larvae[i].alive     = 1;
            if (i >= c->n_larvae) c->n_larvae = i + 1;
            break;
        }
    }
}

/* =========================================================
 *  PRINT COLONY STATE
 * ========================================================= */

static void print_header(void)
{
    printf("%-8s %-6s %-5s %-6s %-6s %-8s %-8s %-8s %-8s\n",
           "Tick", "Day", "Month", "Temp", "Workers", "Larvae",
           "Food", "Queen_meta", "Day/Night");
    printf("%-8s %-6s %-5s %-6s %-6s %-8s %-8s %-8s %-8s\n",
           "--------", "------", "-----", "------", "-------", "------",
           "--------", "--------", "--------");
}

static void print_state(const Colony *c, double temp)
{
    int day   = (int)(c->tick / TICKS_PER_DAY) + 1;
    int month = month_of_tick(c->tick) + 1;
    int n_w   = count_alive_workers(c);
    int n_l   = count_alive_larvae(c);
    const char *dn = is_daytime(c->tick) ? "DAY" : "NIGHT";

    printf("%-8ld %-6d %-5d %-6.1f %-7d %-6d %-8.0f %-8.0f %-8s\n",
           c->tick, day, month, temp,
           n_w, n_l,
           c->food_storage,
           c->queen.repro_reserve,
           dn);
}

/* =========================================================
 *  MAIN SIMULATION LOOP
 * ========================================================= */

static void run_simulation(int max_ticks, int print_interval,
                            int csv_mode, int quiet_mode, unsigned seed)
{
    Colony colony;
    colony_init(&colony);

    /* Tracking metrics for statistical analysis */
    int peak_workers = 0;
    int peak_larvae  = 0;
    double min_food  = colony.food_storage;  /* minimum nest food */
    int extinct      = 0;
    long end_tick    = 0;

    if (!quiet_mode) {
        printf("\n=== ANT HILL SIMULATION ===\n");
        printf("Max duration: %d ticks (%d days)\n\n",
               max_ticks, max_ticks / TICKS_PER_DAY);
        print_header();
    }

    for (long t = 0; t < max_ticks; t++) {
        colony.tick = t;

        double air_temp  = air_temperature(t);
        double nest_temp = nest_temperature(t);
        double air_mf    = metabolic_factor(air_temp);
        double nest_mf   = metabolic_factor(nest_temp);
        int    month     = month_of_tick(t);
        double food_avail = MONTH_FOOD_AVAIL[month];

        /* 1. Food foraging */
        forage(&colony, food_avail, air_mf);

        /* 2. Food distribution */
        feed_colony(&colony, nest_mf);

        /* 2b. Accumulation of the queen's reproductive reserve (fat body).
         *      Evaluated JUST after feeding, when the queen is at her peak
         *      (satiated); only fattens if there is a food surplus. */
        queen_accumulate_repro_reserve(&colony, nest_mf);

        /* 3. Metabolism of all individuals */
        metabolize(&colony, nest_mf, air_mf);

        /* 4. Natural (age-controlled) deaths of workers */
        natural_deaths(&colony);

        /* 4b. Starvation deaths */
        starvation_deaths(&colony);

        /* 5. Emergency cannibalism (sacrifice larvae if mass mortality) */
        emergency_cannibalism(&colony);

        /* 6. Larva development */
        larva_development(&colony, nest_mf);

        /* 7. Queen reproduction */
        queen_reproduce(&colony, nest_mf, month);

        /* Record metrics */
        int cw = count_alive_workers(&colony);
        int cl = count_alive_larvae(&colony);
        if (cw > peak_workers) peak_workers = cw;
        if (cl > peak_larvae)  peak_larvae  = cl;
        if (colony.food_storage < min_food) min_food = colony.food_storage;

        /* Print according to interval */
        if (!quiet_mode && t % print_interval == 0) {
            print_state(&colony, air_temp);
        }

        /* End condition: the queen dies */
        if (!colony.queen.alive) {
            extinct = 1;
            end_tick = t;
            break;
        }

        /* Extinct colony */
        if (count_alive_workers(&colony) == 0 && count_alive_larvae(&colony) == 0) {
            extinct = 1;
            end_tick = t;
            break;
        }
    }

    if (!extinct) end_tick = max_ticks;

    int final_workers = count_alive_workers(&colony);
    int final_larvae  = count_alive_larvae(&colony);

    if (!quiet_mode) {
        printf("\n>>> Simulation completed: %ld ticks (%ld days).\n",
               end_tick, end_tick / TICKS_PER_DAY);
        printf("    Final state: workers=%d, larvae=%d, food=%.0f, queen_meta=%.0f\n",
               final_workers, final_larvae,
               colony.food_storage,
               colony.queen.repro_reserve);
    }

    /* CSV line (one per run) for statistical analysis:
     * seed,temp_profile,food_profile,init_workers,init_larvae,days,
     * final_workers,peak_workers,final_larvae,peak_larvae,
     * final_food,min_food,repro_reserve,extinct,end_tick
     */
    if (csv_mode) {
        /* CSV line with 15 fields, no prefix, in the header's order:
         * seed,temp_id,food_id,init_workers,init_larvae,days,
         * final_workers,peak_workers,final_larvae,peak_larvae,
         * final_food,min_food,repro_reserve,extinct,end_tick */
        printf("%u,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.3f,%.3f,%.3f,%d,%ld\n",
               seed,
               temp_profile_id, food_profile_id,
               INITIAL_WORKERS, INITIAL_LARVAE, max_ticks / TICKS_PER_DAY,
               final_workers, peak_workers, final_larvae, peak_larvae,
               colony.food_storage, min_food, colony.queen.repro_reserve,
               extinct ? 1 : 0, end_tick);
    }
}

/* =========================================================
 *  INTERACTIVE CONFIGURATION MENU
 * ========================================================= */

/* Reads a line from stdin and returns its integer value. *valid=0 if invalid. */
static int read_int_line(int *valid)
{
    char buf[128];
    if (!fgets(buf, sizeof(buf), stdin)) { *valid = 0; return 0; }
    char *p = buf;
    while (*p == ' ' || *p == '\t') p++;
    if (*p == '\n' || *p == '\0') { *valid = 0; return 0; }
    char *end;
    long v = strtol(p, &end, 10);
    if (end == p) { *valid = 0; return 0; }
    *valid = 1;
    return (int)v;
}

static double read_double_line(int *valid)
{
    char buf[128];
    if (!fgets(buf, sizeof(buf), stdin)) { *valid = 0; return 0.0; }
    char *p = buf;
    while (*p == ' ' || *p == '\t') p++;
    if (*p == '\n' || *p == '\0') { *valid = 0; return 0.0; }
    char *end;
    double v = strtod(p, &end);
    if (end == p) { *valid = 0; return 0.0; }
    *valid = 1;
    return v;
}

/* Generic menu: numbered options + a manual entry option.
 * Returns the chosen index (1..n) or n+1 if manual entry was used. */
static int prompt_choice(const char *title, const char *options[], int n_options)
{
    printf("\n%s\n", title);
    for (int i = 0; i < n_options; i++)
        printf("  %d) %s\n", i + 1, options[i]);
    printf("  %d) Enter value manually\n", n_options + 1);
    printf("> ");
    fflush(stdout);

    int valid, choice = read_int_line(&valid);
    while (!valid || choice < 1 || choice > n_options + 1) {
        printf("  Invalid option, try again (1-%d): ", n_options + 1);
        fflush(stdout);
        choice = read_int_line(&valid);
    }
    return choice;
}

static void copy_profile(double dst[12], const double src[12])
{
    for (int i = 0; i < 12; i++) dst[i] = src[i];
}

/* Shifts the temperate profile so its annual mean is annual_mean */
static void set_temp_from_manual(double dst[12], double annual_mean)
{
    double sum = 0.0;
    for (int i = 0; i < 12; i++) sum += PROF_TEMP_TEMPLADO[i];
    double avg = sum / 12.0;
    double offset = annual_mean - avg;
    for (int i = 0; i < 12; i++) dst[i] = PROF_TEMP_TEMPLADO[i] + offset;
}

static void config_temperature(void)
{
    const char *opts[] = {
        "Temperate (northern hemisphere, 4 seasons)",
        "Tropical (warm all year)",
        "Arid / desert (very hot summers)",
        "Wintry / cold (harsh winters)"
    };
    int n = sizeof(opts) / sizeof(opts[0]);
    int c = prompt_choice("Select the TEMPERATURE profile:", opts, n);

    if (c == 1) copy_profile(MONTH_TEMP_BASE, PROF_TEMP_TEMPLADO);
    else if (c == 2) copy_profile(MONTH_TEMP_BASE, PROF_TEMP_TROPICAL);
    else if (c == 3) copy_profile(MONTH_TEMP_BASE, PROF_TEMP_ARIDO);
    else if (c == 4) copy_profile(MONTH_TEMP_BASE, PROF_TEMP_INVERNAL);
    else {
        /* manual: annual mean temperature */
        printf("  Enter the annual mean temperature (e.g. 20): ");
        fflush(stdout);
        int valid;
        double annual = read_double_line(&valid);
        if (!valid) annual = 20.0;
        set_temp_from_manual(MONTH_TEMP_BASE, annual);
        printf("  (Temperate profile shifted to annual mean %.1f °C)\n", annual);
    }

    printf("  Monthly temperatures (°C): ");
    for (int i = 0; i < 12; i++) printf("%.0f%s", MONTH_TEMP_BASE[i], i < 11 ? ", " : "\n");
}

static void config_food(void)
{
    const char *opts[] = {
        "Standard (scarce in winter)",
        "Abundant (high availability all year)",
        "Scarce (limited resources)"
    };
    int n = sizeof(opts) / sizeof(opts[0]);
    int c = prompt_choice("Select the FOOD AVAILABILITY:", opts, n);

    if (c == 1) copy_profile(MONTH_FOOD_AVAIL, PROF_FOOD_ESTANDAR);
    else if (c == 2) copy_profile(MONTH_FOOD_AVAIL, PROF_FOOD_ABUNDANTE);
    else if (c == 3) copy_profile(MONTH_FOOD_AVAIL, PROF_FOOD_ESCASA);
    else {
        printf("  Enter the food factor (0..1, e.g. 0.6): ");
        fflush(stdout);
        int valid;
        double f = read_double_line(&valid);
        if (!valid) f = 0.5;
        if (f < 0.0) f = 0.0;
        if (f > 1.0) f = 1.0;
        for (int i = 0; i < 12; i++) MONTH_FOOD_AVAIL[i] = f;
        printf("  (Fixed factor %.2f for all months)\n", f);
    }

    printf("  Monthly availability: ");
    for (int i = 0; i < 12; i++) printf("%.2f%s", MONTH_FOOD_AVAIL[i], i < 11 ? ", " : "\n");
}

static void config_population(void)
{
    printf("\nSelect the initial WORKER population size:\n");
    printf("  1) Small population (50 workers)\n");
    printf("  2) Medium (200 workers)\n");
    printf("  3) Large (800 workers)\n");
    printf("  4) Enter value manually\n> ");
    fflush(stdout);
    int valid, c = read_int_line(&valid);
    while (!valid || c < 1 || c > 4) {
        printf("  Invalid option (1-4): ");
        fflush(stdout);
        c = read_int_line(&valid);
    }

    if (c == 1) INITIAL_WORKERS = 50;
    else if (c == 2) INITIAL_WORKERS = 200;
    else if (c == 3) INITIAL_WORKERS = 800;
    else {
        printf("  Enter the number of workers (1-%d): ", MAX_WORKERS);
        fflush(stdout);
        int w = read_int_line(&valid);
        if (!valid) w = 200;
        if (w < 1) w = 1;
        if (w > MAX_WORKERS) w = MAX_WORKERS;
        INITIAL_WORKERS = w;
    }

    printf("  Initial larvae (default ~10%% of workers = %d):\n", INITIAL_WORKERS / 10);
    printf("  1) Few larvae (10%% of workers)\n");
    printf("  2) No larvae (0)\n");
    printf("  3) Enter value manually\n> ");
    fflush(stdout);
    c = read_int_line(&valid);
    while (!valid || c < 1 || c > 3) {
        printf("  Invalid option (1-3): ");
        fflush(stdout);
        c = read_int_line(&valid);
    }

    if (c == 1) INITIAL_LARVAE = INITIAL_WORKERS / 10;
    else if (c == 2) INITIAL_LARVAE = 0;
    else {
        printf("  Enter the number of larvae (0-%d): ", MAX_LARVAE);
        fflush(stdout);
        int l = read_int_line(&valid);
        if (!valid) l = INITIAL_WORKERS / 10;
        if (l < 0) l = 0;
        if (l > MAX_LARVAE) l = MAX_LARVAE;
        INITIAL_LARVAE = l;
    }
}

static int config_duration(void)
{
    printf("\nSelect the simulation DURATION:\n");
    printf("  1) 1 month (%d ticks)\n", TICKS_PER_MONTH);
    printf("  2) 3 months (%d ticks)\n", TICKS_PER_MONTH * 3);
    printf("  3) 1 year (%d ticks)\n", MAX_TICKS);
    printf("  4) Enter number of days manually\n> ");
    fflush(stdout);
    int valid, c = read_int_line(&valid);
    while (!valid || c < 1 || c > 4) {
        printf("  Invalid option (1-4): ");
        fflush(stdout);
        c = read_int_line(&valid);
    }

    if (c == 1) return TICKS_PER_MONTH;
    if (c == 2) return TICKS_PER_MONTH * 3;
    if (c == 3) return MAX_TICKS;
    printf("  Enter the number of days to simulate: ");
    fflush(stdout);
    int days = read_int_line(&valid);
    if (!valid || days <= 0) days = 365;
    return days * TICKS_PER_DAY;
}

/* =========================================================
 *  MAIN
 * ========================================================= */

int main(int argc, char *argv[])
{
    unsigned seed = (unsigned)time(NULL);

    int max_ticks      = MAX_TICKS;
    int print_interval = TICKS_PER_DAY;  /* print once per day */

    /* Modes:
     *   No arguments              -> interactive menu.
     *   "anthill N [M]"           -> legacy positional mode (ticks, print interval).
     *   "anthill --seed S --temp X --food Y --workers W --larvae L --days D [--csv] [--quiet]"
     *                             -> reproducible batch mode for experiments.
     *   --csv  : adds a final CSV line with key metrics (for analysis).
     *   --quiet: suppresses the periodic table (only the CSV line).
     */
    int interactive   = 1;
    int csv_mode      = 0;
    int quiet_mode    = 0;
    int days_arg      = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--seed") == 0 && i+1 < argc) {
            seed = (unsigned)strtoul(argv[++i], NULL, 10);
            interactive = 0;
        }
        else if (strcmp(argv[i], "--temp") == 0 && i+1 < argc) {
            const char *v = argv[++i];
            if (strcmp(v, "TEMPLADO") == 0) { copy_profile(MONTH_TEMP_BASE, PROF_TEMP_TEMPLADO); temp_profile_id = 1; }
            else if (strcmp(v, "TROPICAL") == 0) { copy_profile(MONTH_TEMP_BASE, PROF_TEMP_TROPICAL); temp_profile_id = 2; }
            else if (strcmp(v, "ARIDO") == 0) { copy_profile(MONTH_TEMP_BASE, PROF_TEMP_ARIDO); temp_profile_id = 3; }
            else if (strcmp(v, "INVERNAL") == 0) { copy_profile(MONTH_TEMP_BASE, PROF_TEMP_INVERNAL); temp_profile_id = 4; }
            interactive = 0;
        }
        else if (strcmp(argv[i], "--food") == 0 && i+1 < argc) {
            const char *v = argv[++i];
            if (strcmp(v, "ESTANDAR") == 0) { copy_profile(MONTH_FOOD_AVAIL, PROF_FOOD_ESTANDAR); food_profile_id = 1; }
            else if (strcmp(v, "ABUNDANTE") == 0) { copy_profile(MONTH_FOOD_AVAIL, PROF_FOOD_ABUNDANTE); food_profile_id = 2; }
            else if (strcmp(v, "ESCASA") == 0) { copy_profile(MONTH_FOOD_AVAIL, PROF_FOOD_ESCASA); food_profile_id = 3; }
            interactive = 0;
        }
        else if (strcmp(argv[i], "--workers") == 0 && i+1 < argc) {
            INITIAL_WORKERS = atoi(argv[++i]);
            if (INITIAL_WORKERS < 1) INITIAL_WORKERS = 1;
            if (INITIAL_WORKERS > MAX_WORKERS) INITIAL_WORKERS = MAX_WORKERS;
            interactive = 0;
        }
        else if (strcmp(argv[i], "--larvae") == 0 && i+1 < argc) {
            INITIAL_LARVAE = atoi(argv[++i]);
            if (INITIAL_LARVAE < 0) INITIAL_LARVAE = 0;
            if (INITIAL_LARVAE > MAX_LARVAE) INITIAL_LARVAE = MAX_LARVAE;
            interactive = 0;
        }
        else if (strcmp(argv[i], "--days") == 0 && i+1 < argc) {
            days_arg = atoi(argv[++i]);
            if (days_arg <= 0) days_arg = 365;
            max_ticks = days_arg * TICKS_PER_DAY;
            interactive = 0;
        }
        else if (strcmp(argv[i], "--csv") == 0) { csv_mode = 1; interactive = 0; }
        else if (strcmp(argv[i], "--quiet") == 0) { quiet_mode = 1; interactive = 0; }
        else if (i == 1) {
            /* legacy positional mode: first numeric arg = ticks */
            max_ticks = atoi(argv[i]);
            if (i+1 < argc) print_interval = atoi(argv[i+1]);
            interactive = 0;
            break;
        }
    }

    srand(seed);

    if (interactive) {
        printf("=============================================\n");
        printf("   ANT HILL SIMULATOR - CONFIGURATION\n");
        printf("=============================================\n");

        config_temperature();
        config_food();
        config_population();
        max_ticks = config_duration();

        printf("  Print interval (ticks, Enter = 1 day = %d): ",
               TICKS_PER_DAY);
        fflush(stdout);
        int valid;
        int pi = read_int_line(&valid);
        if (valid && pi > 0) print_interval = pi;
        else print_interval = TICKS_PER_DAY;

        printf("\n--- Configuration summary ---\n");
        printf("Initial workers: %d\n", INITIAL_WORKERS);
        printf("Initial larvae:  %d\n", INITIAL_LARVAE);
        printf("Duration:        %d ticks (%d days)\n", max_ticks, max_ticks / TICKS_PER_DAY);
        printf("-----------------------------\n");
    }

    if (max_ticks <= 0)      max_ticks      = MAX_TICKS;
    if (print_interval <= 0) print_interval = TICKS_PER_DAY;

    run_simulation(max_ticks, print_interval, csv_mode, quiet_mode, seed);
    return 0;
}
