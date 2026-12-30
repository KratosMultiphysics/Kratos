#ifdef FP64
#define R double
#define TWO_PI 6.28318530717958647693LF
#define R2 dvec2
#define R3 dvec3
#define R4 dvec4
#define M2 dmat2
#define M3 dmat3
#define M4 dmat4
#define EPS R(2.220446049250313e-16LF)
#else
#define R float
#define TWO_PI 6.28318530717958647693
#define R2 vec2
#define R3 vec3
#define R4 vec4
#define M2 mat2
#define M3 mat3
#define M4 mat4
#define EPS R(1.1920928955078125e-7)
#endif

#include "layout.inc"
layout(std430, set=0, binding=0) buffer Graph { Layout m; int ids[]; };
layout(std430, set=0, binding=1) buffer Workspace { R v[]; };
layout(std430, set=0, binding=2) buffer Factors { R a[]; };
layout(push_constant) uniform Parameters { int first, count, panel, mode; } pc;

bool finite_number(R x) { return !isnan(x) && !isinf(x); }
R sq(R x) { return x*x; }
int index1() { return int(gl_GlobalInvocationID.x); }
