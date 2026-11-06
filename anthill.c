/*
 * anthill.c — Simulación de un hormiguero
 *
 * Cada iteración = 10 minutos de tiempo simulado.
 * Sistema día/noche y estaciones afectan la temperatura.
 * La temperatura modifica el metabolismo (MTE: Metabolic Theory of Ecology).
 * Inspirado en: Guo Xiaohui (2014), ETSU.
 *
 * Tipos de hormigas:
 *   - Reina (1)
 *   - Obreras (trabajadoras activas 60% + inactivas 40%)
 *   - Larvas (jóvenes, no trabajan, se convierten en obreras tras LARVA_DEV_TICKS)
 *
 * Compilar: gcc -o anthill anthill.c -lm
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
 *  CONSTANTES DE CONFIGURACIÓN
 * ========================================================= */

/* Tiempo */
#define TICKS_PER_HOUR      6        /* 6 iteraciones = 1 hora */
#define HOURS_PER_DAY       24
#define TICKS_PER_DAY       (TICKS_PER_HOUR * HOURS_PER_DAY)   /* 144 */
#define DAYS_PER_MONTH      30
#define TICKS_PER_MONTH     (TICKS_PER_DAY * DAYS_PER_MONTH)
#define MAX_TICKS           (TICKS_PER_MONTH * 12)  /* 1 año */

/* Desarrollo de larvas: 21 días = 3 semanas (valor biológico razonable) */
#define LARVA_DEV_TICKS     (21 * TICKS_PER_DAY)

/* Temperatura base por mes (°C, hemisferio norte, zona templada) */
static const double MONTH_TEMP_BASE[12] = {
     2.0,  3.0,  7.0, 13.0, 18.0, 23.0,
    26.0, 25.0, 20.0, 14.0,  7.0,  3.0
};

/* Amplitud diurna (diferencia max-min durante el día) */
#define TEMP_DIURNAL_AMP    8.0

/* Temperatura de referencia del modelo (20 °C en Kelvin) */
#define T0_CELSIUS          20.0
#define CELSIUS_TO_K        273.15
#define T0_K                (T0_CELSIUS + CELSIUS_TO_K)

/* Parámetros de la ecuación MTE (Metabolic Theory of Ecology):
 *   metabolic_factor = exp(E_over_k * Tc / (T * T0))
 *   Ei/k ≈ 0.65 eV / 8.617e-5 eV/K  ≈ 7542 K
 * Este factor AUMENTA con la temperatura (más calor → más metabolismo).
 *
 * Para simular que el FRÍO también aumenta el consumo (termorregulación),
 * usamos un factor de frío adicional que es alto cuando la temp es baja:
 *   cold_factor = 1 + max(0, (T_ref - T_actual) / T_ref) * COLD_STRESS_SCALE
 */
#define E_OVER_K            7542.0   /* Ei/k en Kelvin */
#define COLD_STRESS_SCALE      2.0   /* multiplicador máximo de estrés frío */

/* Energía base (en unidades "eu"):
 * Escaladas para 10-min ticks.
 * Basado en la tesis (valores /min × 10 para /10-min tick).
 */
#define WORKER_METAB_REST        5.0    /* eu/tick en condiciones estándar (20°C) */
#define WORKER_METAB_INACTIVE    2.0    /* obreras inactivas (40%) */
#define LARVA_METAB_BASE         3.0    /* eu/tick */
#define LARVA_METAB_GROWTH       8.0    /* eu/tick extra para crecer */
#define QUEEN_METAB_BASE        30.0    /* eu/tick */
#define QUEEN_METAB_REPRO     1500.0    /* eu/tick cuando pone larvas */

/* Energía inicial (paper: unidades × 10^-4 J) */
#define WORKER_ENERGY_INIT    38000.0
#define LARVA_ENERGY_INIT     15200.0
#define QUEEN_ENERGY_INIT    380000.0

/* Umbrales de hambre */
#define WORKER_HUNGER_THRESHOLD   8000.0
#define LARVA_HUNGER_THRESHOLD    5000.0
#define QUEEN_HUNGER_THRESHOLD   80000.0

/* Umbral de muerte por inanición */
#define WORKER_DEATH_ENERGY      1000.0
#define LARVA_DEATH_ENERGY        500.0   /* larvas mueren si caen por debajo de esto */
#define QUEEN_DEATH_ENERGY      10000.0

/* Malnutrición de larvas:
 * Si la energía cae por debajo de LARVA_MALNOURISH_THRESHOLD, la larva está
 * malnutrida y acumula ticks de retraso que frenan su desarrollo.
 * Cada tick malnutrido añade LARVA_DELAY_FACTOR ticks extra de desarrollo.
 */
#define LARVA_MALNOURISH_THRESHOLD  (LARVA_HUNGER_THRESHOLD * 0.7)
#define LARVA_DELAY_FACTOR           2    /* 1 tick hambriento = 2 ticks de retraso */

/* Canibalismo de emergencia:
 * Si la tasa de muerte de obreras en la última ventana de tiempo supera
 * WORKER_DEATH_RATE_THRESHOLD (muertes/tick), la colonia sacrifica larvas
 * para añadirlas a la reserva de comida.
 * EMERGENCY_WINDOW_TICKS: ventana en ticks para contar muertes (~12 horas).
 */
#define WORKER_DEATH_RATE_THRESHOLD  0.5   /* muertes/tick promedio = crisis */
#define EMERGENCY_WINDOW_TICKS       72    /* 12 horas */

/*
 * Comida — recolección: cada obrera activa trae 0.003 unidades/tick en condiciones óptimas.
 * Con 200 obreras activas (120 activas) en verano (factor 1.0 × mte ≈ 1.0):
 *   120 × 0.003 × 4400 = 1584 eu/tick ingreso
 * Metabolismo total 200 obreras (en verano, mfactor ≈ 1.0):
 *   120 × 5.0 + 80 × 2.0 = 760 eu/tick salida
 * → superávit positivo en verano, permite acumular para invierno.
 * En invierno (mfactor ≈ 2.0 por frío, food_avail ≈ 0.1, no hay recolección de noche):
 *   Ingreso: 120 × 0.003 × 0.1 × 4400 × (horas_dia/24) ≈ ~100 eu/tick
 *   Gasto: 200 × 5.0 × 2.0 = 2000 eu/tick → déficit → la colonia consume reservas.
 */
#define FOOD_ENERGY_PER_UNIT    4400.0   /* eu por unidad de comida */
#define FOOD_PER_WORKER_FORAGE  0.003    /* unidades traídas por tick por obrera activa */

/* Disponibilidad de alimento base por mes (factor 0..1) */
static const double MONTH_FOOD_AVAIL[12] = {
    0.10, 0.12, 0.25, 0.55, 0.80, 1.00,
    0.95, 0.90, 0.70, 0.45, 0.20, 0.12
};

/* Umbral de comida en reserva (energía total) para considerar "poca comida" */
#define FOOD_LOW_THRESHOLD      (50.0 * WORKER_ENERGY_INIT)     /* relativo a población */
#define FOOD_CRITICAL_THRESHOLD (10.0 * WORKER_ENERGY_INIT)

/* Fracción de inactivas */
#define INACTIVE_FRACTION       0.40

/* Capacidad máxima de obreras */
#define MAX_WORKERS            2000
#define MAX_LARVAE             500
#define INITIAL_WORKERS        200
#define INITIAL_LARVAE          20

/* Probabilidad base de que la reina ponga una larva por tick
 * (reducida en invierno y con poca comida) */
#define QUEEN_LAY_BASE_PROB     0.05

/* Fracción del cuerpo de una obrera muerta que va a la reserva de comida */
#define CANNIBAL_ENERGY_FRAC    0.50

/* =========================================================
 *  ESTRUCTURAS DE DATOS
 * ========================================================= */

typedef struct {
    double energy;
    int    age_ticks;        /* edad en ticks */
    int    alive;
} Worker;

typedef struct {
    double energy;
    int    age_ticks;        /* tiempo cronológico desde que nació */
    int    dev_delay;        /* ticks de retraso acumulados por malnutrición */
    int    alive;
} Larva;

typedef struct {
    double energy;
    int    alive;
} Queen;

typedef struct {
    /* Población */
    Queen   queen;
    Worker  workers[MAX_WORKERS];
    int     n_workers;
    Larva   larvae[MAX_LARVAE];
    int     n_larvae;

    /* Recursos */
    double food_storage;    /* energía almacenada en el nido */

    /* Seguimiento de muertes de obreras para canibalismo de emergencia */
    int    worker_deaths_window;   /* muertes acumuladas en la ventana actual */
    long   window_start_tick;      /* tick en que empezó la ventana */

    /* Tiempo */
    long   tick;            /* iteración actual */
} Colony;

/* =========================================================
 *  FUNCIONES DE TEMPERATURA
 * ========================================================= */

/* Temperatura del aire en un tick dado (día del año + hora) */
static double air_temperature(long tick)
{
    int day_of_year = (int)(tick / TICKS_PER_DAY) % 365;
    int month       = (day_of_year * 12) / 365;
    if (month < 0)  month = 0;
    if (month > 11) month = 11;

    /* Variación entre meses: interpolación suave con coseno */
    double month_f  = (double)(day_of_year * 12) / 365.0;
    int    m0       = (int)month_f % 12;
    int    m1       = (m0 + 1) % 12;
    double frac     = month_f - floor(month_f);
    double base_temp = MONTH_TEMP_BASE[m0] * (1.0 - frac) + MONTH_TEMP_BASE[m1] * frac;

    /* Ciclo diurno: pico a las 14h, mínimo a las 4h */
    int tick_in_day  = (int)(tick % TICKS_PER_DAY);
    double hour      = (double)tick_in_day / TICKS_PER_HOUR;
    double diurnal   = TEMP_DIURNAL_AMP * sin((hour - 4.0) * M_PI / 20.0);
    if (hour < 4.0 || hour > 24.0) diurnal = 0.0; /* simplificación noche fría */

    return base_temp + diurnal;
}

/* Temperatura del nido ≈ temperatura del suelo (Zheng et al. 1993) */
static double nest_temperature(long tick)
{
    return 0.89 * air_temperature(tick) + 2.31;
}

/* Factor metabólico total por temperatura.
 *
 * Componente MTE (Metabolic Theory of Ecology):
 *   mte = exp(E/k * Tc / (T * T0))  donde Tc = T - T0
 *   → > 1 cuando hace calor (mayor metabolismo), < 1 cuando hace frío.
 *
 * Componente de estrés por frío (termorregulación endogenous cost):
 *   cold = 1 + max(0, (T0 - T_actual) / T0) * COLD_STRESS_SCALE
 *   → simula que en frío las hormigas necesitan más energía para mantener
 *     sus procesos vitales, tal como indica el enunciado.
 *
 * El factor final combina ambos efectos: las hormigas consumen más en calor
 * extremo (MTE) Y en frío extremo (cold stress), con mínimo alrededor de 20°C.
 */
static double metabolic_factor(double temp_celsius)
{
    double T  = temp_celsius + CELSIUS_TO_K;
    double Tc = T - T0_K;

    /* MTE: metabolismo aumenta con temperatura */
    double exponent = E_OVER_K * Tc / (T * T0_K);
    if (exponent >  3.0) exponent =  3.0;
    if (exponent < -3.0) exponent = -3.0;
    double mte = exp(exponent);

    /* Frío: cuando la temperatura cae bajo T0, el costo aumenta */
    double cold_stress = 0.0;
    if (temp_celsius < T0_CELSIUS) {
        cold_stress = ((T0_CELSIUS - temp_celsius) / T0_CELSIUS) * COLD_STRESS_SCALE;
    }
    double cold = 1.0 + cold_stress;

    /* Combinamos: en verano domina MTE, en invierno domina cold stress */
    return mte * cold;
}

/* =========================================================
 *  UTILIDADES
 * ========================================================= */

static int month_of_tick(long tick)
{
    int day = (int)(tick / TICKS_PER_DAY) % 365;
    return (day * 12) / 365;
}

static int is_winter(int month)
{
    /* Meses de invierno: diciembre(11), enero(0), febrero(1) */
    return (month == 11 || month == 0 || month == 1);
}

static int is_daytime(long tick)
{
    int tick_in_day = (int)(tick % TICKS_PER_DAY);
    double hour     = (double)tick_in_day / TICKS_PER_HOUR;
    return (hour >= 7.0 && hour < 20.0);
}

/* Número de obreras activas (60%) */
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
 *  INICIALIZACIÓN
 * ========================================================= */

static void colony_init(Colony *c)
{
    memset(c, 0, sizeof(Colony));

    c->queen.energy = QUEEN_ENERGY_INIT;
    c->queen.alive  = 1;

    c->n_workers = INITIAL_WORKERS;
    for (int i = 0; i < INITIAL_WORKERS; i++) {
        c->workers[i].energy    = WORKER_ENERGY_INIT;
        c->workers[i].age_ticks = rand() % (TICKS_PER_DAY * 60); /* edad aleatoria inicial */
        c->workers[i].alive     = 1;
    }

    c->n_larvae = INITIAL_LARVAE;
    for (int i = 0; i < INITIAL_LARVAE; i++) {
        c->larvae[i].energy    = LARVA_ENERGY_INIT;
        c->larvae[i].age_ticks = rand() % (LARVA_DEV_TICKS / 2);
        c->larvae[i].alive     = 1;
    }

    /* Reserva inicial de comida: ~35 mg equivalente según el paper */
    c->food_storage = 35.0 * FOOD_ENERGY_PER_UNIT;

    c->worker_deaths_window = 0;
    c->window_start_tick    = 0;
    c->tick = 0;
}

/* =========================================================
 *  RECOLECCIÓN DE ALIMENTO
 *  Sólo obreras activas durante el día recogen comida.
 * ========================================================= */

static void forage(Colony *c, double food_avail_factor, double mfactor)
{
    if (!is_daytime(c->tick)) return;  /* no salen de noche */

    int active = count_active_workers(c);
    /* Cada obrera activa trae comida proporcional a la disponibilidad y temperatura */
    double gathered = active * FOOD_PER_WORKER_FORAGE * food_avail_factor * mfactor;
    c->food_storage += gathered * FOOD_ENERGY_PER_UNIT;
}

/* =========================================================
 *  METABOLISMO Y ALIMENTACIÓN
 * ========================================================= */

/* Distribuye comida a quien la necesite. Prioridad: reina > larvas > obreras */
static void feed_colony(Colony *c, double nest_mfactor)
{
    /* — Reina — */
    if (c->queen.alive && c->queen.energy < QUEEN_HUNGER_THRESHOLD) {
        double need = QUEEN_HUNGER_THRESHOLD - c->queen.energy;
        double avail = fmin(need, c->food_storage);
        c->queen.energy   += avail;
        c->food_storage   -= avail;
    }

    /* — Larvas — */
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

    /* — Obreras (sólo las que tienen hambre) — */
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
    (void)nest_mfactor; /* reservado para extensiones futuras */
}

/* Aplica metabolismo basal a cada individuo */
static void metabolize(Colony *c, double nest_mfactor, double air_mfactor)
{
    /* Obreras activas (60%): metabolismo de descanso + algo de locomoción */
    /* Obreras inactivas (40%): sólo metabolismo de descanso reducido */
    int active_count   = count_active_workers(c);
    int processed_active = 0;

    for (int i = 0; i < c->n_workers; i++) {
        if (!c->workers[i].alive) continue;
        c->workers[i].age_ticks++;

        double base_cost;
        if (processed_active < active_count) {
            /* Obrera activa: metabolismo completo */
            base_cost = WORKER_METAB_REST * nest_mfactor;
            processed_active++;
        } else {
            /* Obrera inactiva: consumo reducido */
            base_cost = WORKER_METAB_INACTIVE * nest_mfactor;
        }
        c->workers[i].energy -= base_cost;
    }

    /* Larvas: metabolismo basal + crecimiento
     * Si la larva está malnutrida, acumula dev_delay (tiempo de desarrollo perdido). */
    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;
        c->larvae[i].age_ticks++;
        double larva_cost = (LARVA_METAB_BASE + LARVA_METAB_GROWTH) * nest_mfactor;
        c->larvae[i].energy -= larva_cost;

        /* Malnutrición: si la energía cae bajo el umbral, penalizar desarrollo */
        if (c->larvae[i].energy < LARVA_MALNOURISH_THRESHOLD) {
            c->larvae[i].dev_delay += LARVA_DELAY_FACTOR;
        }
    }

    /* Reina: metabolismo base (costo de reproducción se suma en queen_reproduce) */
    if (c->queen.alive) {
        c->queen.energy -= QUEEN_METAB_BASE * nest_mfactor;
    }

    (void)air_mfactor;
}

/* =========================================================
 *  MUERTE POR INANICIÓN
 * ========================================================= */

static void starvation_deaths(Colony *c)
{
    /* Obreras mueren de hambre; su cuerpo aporta comida (canibalismo).
     * Contamos las muertes para el detector de crisis. */
    for (int i = 0; i < c->n_workers; i++) {
        if (!c->workers[i].alive) continue;
        if (c->workers[i].energy <= WORKER_DEATH_ENERGY) {
            c->workers[i].alive = 0;
            c->food_storage += CANNIBAL_ENERGY_FRAC * WORKER_ENERGY_INIT;
            c->worker_deaths_window++;
        }
    }

    /* Larvas mueren de hambre si su energía cae bajo LARVA_DEATH_ENERGY.
     * Su cuerpo también se añade a la reserva. */
    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;
        if (c->larvae[i].energy <= LARVA_DEATH_ENERGY) {
            c->larvae[i].alive = 0;
            c->food_storage += CANNIBAL_ENERGY_FRAC * LARVA_ENERGY_INIT;
        }
    }

    /* Reina: si muere, la simulación terminará en el loop principal */
    if (c->queen.alive && c->queen.energy <= QUEEN_DEATH_ENERGY) {
        c->queen.alive = 0;
    }
}

/* =========================================================
 *  CANIBALISMO DE EMERGENCIA
 *  Si las obreras mueren a una tasa alta (crisis de inanición masiva),
 *  la colonia sacrifica larvas para recuperar energía de la reserva.
 * ========================================================= */

static void emergency_cannibalism(Colony *c)
{
    /* Renovar ventana de conteo si ha pasado EMERGENCY_WINDOW_TICKS */
    if (c->tick - c->window_start_tick >= EMERGENCY_WINDOW_TICKS) {
        double elapsed = (double)(c->tick - c->window_start_tick);
        double death_rate = (elapsed > 0)
            ? (double)c->worker_deaths_window / elapsed
            : 0.0;

        if (death_rate >= WORKER_DEATH_RATE_THRESHOLD) {
            /* Crisis detectada: sacrificar todas las larvas vivas */
            int sacrificed = 0;
            for (int i = 0; i < c->n_larvae; i++) {
                if (!c->larvae[i].alive) continue;
                c->larvae[i].alive = 0;
                c->food_storage += CANNIBAL_ENERGY_FRAC * LARVA_ENERGY_INIT;
                sacrificed++;
            }
            if (sacrificed > 0) {
                /* Mensaje de evento en stderr para no mezclar con la tabla */
                fprintf(stderr,
                    "[DIA %ld] EMERGENCIA: tasa de muerte=%.2f/tick — "
                    "%d larvas sacrificadas (comida recuperada: %.0f eu)\n",
                    c->tick / TICKS_PER_DAY,
                    death_rate, sacrificed,
                    sacrificed * CANNIBAL_ENERGY_FRAC * LARVA_ENERGY_INIT);
            }
        }

        /* Resetear ventana */
        c->worker_deaths_window = 0;
        c->window_start_tick    = c->tick;
    }
}

/* =========================================================
 *  DESARROLLO DE LARVAS → OBRERAS
 * ========================================================= */

static void larva_development(Colony *c, double nest_mfactor)
{
    /* Tiempo base de desarrollo ajustado por temperatura (MTE):
     * más calor → desarrollo más rápido; más frío → más lento. */
    double dev_ticks_base = LARVA_DEV_TICKS / nest_mfactor;
    if (dev_ticks_base < LARVA_DEV_TICKS * 0.5) dev_ticks_base = LARVA_DEV_TICKS * 0.5;
    if (dev_ticks_base > LARVA_DEV_TICKS * 2.0) dev_ticks_base = LARVA_DEV_TICKS * 2.0;

    for (int i = 0; i < c->n_larvae; i++) {
        if (!c->larvae[i].alive) continue;

        /* Tiempo de desarrollo efectivo = base + penalización por malnutrición.
         * dev_delay se acumula en metabolize() cuando la larva tiene poca energía. */
        int dev_ticks_effective = (int)dev_ticks_base + c->larvae[i].dev_delay;

        if (c->larvae[i].age_ticks >= dev_ticks_effective) {
            /* La larva se convierte en obrera */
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

/* =========================================================
 *  REPRODUCCIÓN DE LA REINA
 * ========================================================= */

static void queen_reproduce(Colony *c, double nest_mfactor, int month)
{
    if (!c->queen.alive) return;

    /* Escalar los umbrales de comida con la población actual */
    int n_pop = total_population(c);
    double food_critical = FOOD_CRITICAL_THRESHOLD * (n_pop > 0 ? n_pop : 1);
    double food_low      = FOOD_LOW_THRESHOLD      * (n_pop > 0 ? n_pop : 1);

    /* Sin comida crítica: la reina no pone */
    if (c->food_storage < food_critical) return;

    /* Probabilidad de puesta, reducida en invierno y con poca comida */
    double prob = QUEEN_LAY_BASE_PROB;

    if (is_winter(month))                      prob *= 0.20;
    if (c->food_storage < food_low)            prob *= 0.40;

    /* En temperaturas más cálidas (mte > 1) la reina es más prolífica */
    prob *= fmin(nest_mfactor, 2.0);

    /* Decisión estocástica */
    double r = (double)rand() / RAND_MAX;
    if (r > prob) return;

    /* La reina pone una larva si hay espacio */
    if (count_alive_larvae(c) >= MAX_LARVAE) return;

    /* Costo energético de la reproducción */
    double repro_cost = QUEEN_METAB_REPRO * nest_mfactor;
    if (c->queen.energy < QUEEN_HUNGER_THRESHOLD + repro_cost) return;

    c->queen.energy -= repro_cost;

    /* Buscar slot libre para la larva */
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
 *  IMPRIMIR ESTADO DE LA COLONIA
 * ========================================================= */

static void print_header(void)
{
    printf("%-8s %-6s %-5s %-6s %-6s %-8s %-8s %-8s %-8s\n",
           "Tick", "Dia", "Mes", "Temp", "Obreras", "Larvas",
           "Comida", "E_reina", "Dia/Noche");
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
    const char *dn = is_daytime(c->tick) ? "DIA" : "NOCHE";

    printf("%-8ld %-6d %-5d %-6.1f %-7d %-6d %-8.0f %-8.0f %-8s\n",
           c->tick, day, month, temp,
           n_w, n_l,
           c->food_storage,
           c->queen.energy,
           dn);
}

/* =========================================================
 *  BUCLE PRINCIPAL DE SIMULACIÓN
 * ========================================================= */

static void run_simulation(int max_ticks, int print_interval)
{
    Colony colony;
    colony_init(&colony);

    printf("\n=== SIMULACIÓN DE HORMIGUERO ===\n");
    printf("Duración máxima: %d ticks (%d días)\n\n",
           max_ticks, max_ticks / TICKS_PER_DAY);

    print_header();

    for (long t = 0; t < max_ticks; t++) {
        colony.tick = t;

        double air_temp  = air_temperature(t);
        double nest_temp = nest_temperature(t);
        double air_mf    = metabolic_factor(air_temp);
        double nest_mf   = metabolic_factor(nest_temp);
        int    month     = month_of_tick(t);
        double food_avail = MONTH_FOOD_AVAIL[month];

        /* 1. Recolección de alimento */
        forage(&colony, food_avail, air_mf);

        /* 2. Distribución de comida */
        feed_colony(&colony, nest_mf);

        /* 3. Metabolismo de todos los individuos */
        metabolize(&colony, nest_mf, air_mf);

        /* 4. Muertes por inanición */
        starvation_deaths(&colony);

        /* 5. Canibalismo de emergencia (sacrificar larvas si hay mortalidad masiva) */
        emergency_cannibalism(&colony);

        /* 6. Desarrollo de larvas */
        larva_development(&colony, nest_mf);

        /* 7. Reproducción de la reina */
        queen_reproduce(&colony, nest_mf, month);

        /* Imprimir según intervalo */
        if (t % print_interval == 0) {
            print_state(&colony, air_temp);
        }

        /* Condición de fin: la reina muere */
        if (!colony.queen.alive) {
            printf("\n>>> La reina ha muerto en el tick %ld (día %ld). FIN.\n",
                   t, t / TICKS_PER_DAY);
            return;
        }

        /* Colonia extinta */
        if (count_alive_workers(&colony) == 0 && count_alive_larvae(&colony) == 0) {
            printf("\n>>> La colonia se ha extinguido en el tick %ld. FIN.\n", t);
            return;
        }
    }

    printf("\n>>> Simulación completada: %d ticks (%d días).\n",
           max_ticks, max_ticks / TICKS_PER_DAY);
    printf("    Estado final: obreras=%d, larvas=%d, comida=%.0f, energía reina=%.0f\n",
           count_alive_workers(&colony),
           count_alive_larvae(&colony),
           colony.food_storage,
           colony.queen.energy);
}

/* =========================================================
 *  MAIN
 * ========================================================= */

int main(int argc, char *argv[])
{
    srand((unsigned)time(NULL));

    /* Opciones:
     *   argv[1] = número de ticks a simular (default: 1 año = MAX_TICKS)
     *   argv[2] = intervalo de impresión en ticks (default: 1 día = TICKS_PER_DAY)
     */
    int max_ticks      = MAX_TICKS;
    int print_interval = TICKS_PER_DAY;  /* imprimir una vez por día */

    if (argc >= 2) max_ticks      = atoi(argv[1]);
    if (argc >= 3) print_interval = atoi(argv[2]);

    if (max_ticks <= 0)      max_ticks      = MAX_TICKS;
    if (print_interval <= 0) print_interval = TICKS_PER_DAY;

    run_simulation(max_ticks, print_interval);
    return 0;
}
