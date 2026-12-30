// All equation numbers and element offsets are indirect. Shape tables use
// Kratos node order and physical quadrature gradients are computed once.
int stage_start() { return m.stages + ST*ids[STAGE]; }
bool option(int flag) { return (ids[stage_start()] & flag) != 0; }
int flags(int i) { return ids[m.constraints+ids[STAGE]*m.n+i]; }
bool live(int e) { return ids[STAGE] >= ids[e+START] && ids[STAGE] < ids[e+STOP]; }
int equation(int e, int i) { return ids[ids[e+DOF]+i]; }
int pressure_nodes(int e) { return ids[e+ND]-m.dim*ids[e+BINDEX]; }
int pressure_geometry(int e, int g) { return ids[e+PRESSURE_RULE]==0 ? g : g+4*ids[e+BINDEX]; }
int geo(int e, int q)
{
    int n=ids[e+BINDEX]+(ids[e+PRESSURE_RULE]==0 ? 0 : pressure_nodes(e));
    return m.geometry+ids[e+GEO]+q*(2+4*n);
}
R3 load3(int base) { return R3(v[base],v[base+1],v[base+2]); }
void store3(int base, R3 value) { v[base]=value.x; v[base+1]=value.y; v[base+2]=value.z; }
R3 node_position(int e, int j) { return load3(m.coordinates+3*ids[ids[e+NODES]+j]); }
R3 grad(int g, int j) { return load3(g+2+4*j); }
R shape(int g, int j) { return v[g+5+4*j]; }
int state(int i, int trial) { return m.history+m.history_width*(i+((ids[ACCEPTED]+trial)&1)*m.points); }
int pressure(int i, int trial) { return m.pressure+i+((ids[ACCEPTED]+trial)&1)*m.cells; }
int aux(int e) { return m.increments+ids[e+AUX]; }
int sample_start() { return m.samples+ids[STAGE]*(m.supports+m.ncapture); }
int tangent_size() { return m.dim==3 ? 6 : (m.axis==1 ? 4 : 3); }
R hoop(int g, int ip, int j) { return m.axis==1 ? shape(g,j)*v[m.radius+ip] : R(0); }
R frac() { return v[GOAL]-v[FRACTION]; }
bool with_tangent() { return ids[PHASE] == CORRECT || ids[PHASE] == RESET_STEP; }
bool in_progress() { return ids[STATUS] == 0 && ids[PHASE]!=KRYLOV; }
R3 motion(int e, int node, int offset)
{
    int j = node*m.dim;
    return R3(v[offset+equation(e,j)], v[offset+equation(e,j+1)],
              m.dim==3 ? v[offset+equation(e,j+2)] : R(0));
}

// GLSL double precision has no native pow/log/exp. Near unity use the same
// cancellation-free log1p and expm1 series in both precision variants.
R ln_positive(R x)
{
#ifdef FP64
    int e;
    R f = frexp(x,e);
    if (f < 0.70710678118654752440LF) { f *= 2; --e; }
    R t = (f-1)/(f+1), y = 0;
    for (int i=23; i>=1; i-=2) y = 1/R(i) + t*t*y;
    return 2*t*y + R(e)*0.69314718055994530942LF;
#else
    return log(x);
#endif
}
R exponential(R x)
{
#ifdef FP64
    int e = int(round(x*1.4426950408889634074LF));
    R f = (x - R(e)*0.69314718036912381649LF) - R(e)*1.9082149292705877e-10LF;
    R y = 1;
    for (int j=16; j>=1; --j) y = 1 + y*(f/R(j));
    return ldexp(y,e);
#else
    return exp(x);
#endif
}
R power(R x, R b)
{
#ifdef FP64
    return exponential(b * ln_positive(x));
#else
    return pow(x,b);
#endif
}
R log_plus(R x)
{
    if (abs(x) > R(.25)) return ln_positive(1+x);
    R t = x/(2+x), t2 = t*t;
#ifdef FP64
    R y = 1;
    for (int j=21; j>=1; j-=2) y = 1/R(j)+t2*y;
    return 2*t*y;
#else
    return 2*t*(1+t2*(R(1)/3+t2*(R(1)/5+t2*(R(1)/7+t2/9))));
#endif
}
R exp_minus(R x)
{
    if (abs(x) > R(.5)) return exponential(x)-1;
    R y = 1;
#ifdef FP64
    for (int j=16; j>=2; --j) y = 1 + y*(x/R(j));
#else
    for (int j=9; j>=2; --j) y = 1 + y*(x/R(j));
#endif
    return x*y;
}
