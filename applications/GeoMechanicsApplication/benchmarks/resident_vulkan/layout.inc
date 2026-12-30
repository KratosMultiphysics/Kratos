// Shared C++ / std430 ABI. All offsets count scalar entries, never bytes.
struct Layout {
    int n, nnz, rows, cols, matrix, rhs, direction, scale, scatter;
    int fronts, solution, work, temp, axis, vertical;
    int dim, cells, points, elements, point_cell, geometry, coordinates;
    int radius, flags, tangent, change, history, pressure, volume, invalid;
    int assembly, feedback, previous_load, load_increment, hydraulic;
    int stages, stage_data, nstage, constraints, loads, prescribed, predictor;
    int u, du, trial, force, accepted, release, increments, reactions;
    int capture, ncapture, samples, records, capacity, supports;
    int krylov, max_iterations, partials, history_width, slices;
};

const int F_SIZE = 10;
const int BLOCK = 16;
const int HEAD = 64;
const int STATUS = 0;
const int PHASE = 1;
const int LINEAR_ERROR = 2;
const int SOLVE = 3;
const int FRONT_LIMIT = 3072;
const int SLICE = 32;

// Element metadata. Each block can have its own connectivity and integration rule.
const int ES = 17;
const int KIND = 0, ND = 1, NQ = 2, IP = 3, LD = 4, DOF = 5, MAT = 6;
const int RULE = 7, GEO = 8, MAP = 9, START = 10, STOP = 11, AUX = 12;
const int NODES = 13, OUT_ID = 14, BINDEX = 15;
const int PRESSURE_RULE = 16;
const int ELASTIC = 0, HARDENING = 1, SCALAR = 3, OPERATOR = 4, BAR = 5, BEAM = 6;
const int ORIGINAL = 7, MODIFIED = 8, SOFT = 9, CREEP = 10;
const int EXPONENT = 40, GAMMA07 = 41, VOID_RATIO=42, MP = 43;
const int FLOW_X = 33, FLOW_Y = 34, FLOW_Z = 35, COMPRESS = 36, K_CHANGE = 37;
const int PRESSURE_SCALE = 38, COUPLED = 39;
const int LAMBDA = 24, KAPPA = 25, CAP_SLOPE = 26, PC_INITIAL = 27, SHEAR = 28;
const int MU_STAR = 29, TAU = 30, SIN_PSI = 31, SPLITS = 32;
// Hardening Soil cards have no creep time and use its slot for the cutoff flag.
const int TENSION = 30;
const int E_MOD = 0, POISSON = 1, K_ZERO = 2, V_INIT = 3, V_GRAD = 4, OCR = 5;
const int BODY = 6, WATER = 7, BULK = 8, UNDRAINED = 9, MEASURE = 10, E_FIFTY = 11;
const int SHIFT = 12, STRENGTH = 13, ALPHA = 14, ASPECT = 15, HREF = 16, RATIO = 17;
const int G_ZERO = 18, SIN_PHI = 19, POWER = 21, PREF = 22, PMIN = 23;

const int ST = 4, PARAMS = 7;
const int REBUILD = 1, ZERO_U = 2, SEARCH = 4, PREDICT = 8, ADAPT = 16, SUDDEN = 32, FEEDBACK = 64;
const int BEGIN_STAGE = 0, RESET_STEP = 1, CORRECT = 2, TRIAL = 4, COMMIT = 5, DONE = 6;
const int STAGE = 3, ITER = 4, ACCEPTED = 5, CUTS = 6, NEWTON = 7;
const int BAD = 8, VISITS = 9, STATION = 10, RETRIES = 11, FAULT = 12, COMPLETED = 13;
const int FRACTION = 0, GOAL = 1, DELTA = 2, BASE_NORM = 3, NORM = 4;
const int LENGTH = 5, BEST = 6, ALPHA_BEST = 7, PRED_FACTOR = 8, FIRST_NORM = 9;
const int RECORD_SIZE = 17;

const int KRYLOV = 7, LINEAR_STEP = 14, LINEAR_ITERATIONS = 15;
const int LAST_RHO = 10, STEP_ALPHA = 11, OMEGA = 12, BETA = 13, TARGET_NORM2 = 14;
const int KRYLOV_TOL = 15;
