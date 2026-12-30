// The first component is a scalar. The other three components carry its
// derivatives, by principal stress or by three strain components at a time.
#define J R4
J scalar(R x) { return J(x,0,0,0); }
J product(J a0, J b) { return a0*b.x + J(0,a0.x*b.yzw); }
J ratio(J a0, J b)
{
    R t=a0.x/b.x;
    return J(t,(a0.yzw-t*b.yzw)/b.x);
}
J squared(J x) { return J(x.x*x.x,2*x.x*x.yzw); }
J greater(J x, J y) { return x.x>y.x?x:y; }
J lower(J x, J y) { return x.x<=y.x?x:y; }
J positive(J x) { return x.x>0?x:J(0); }
J root(J x) {
    if (x.x<=0) return J(0);
    R t=sqrt(x.x);
    return J(t,R(.5)/t*x.yzw);
}
J raised(J x, R b)
{
    R t=power(x.x,b);
    return J(t,(b*t/x.x)*x.yzw);
}
struct HSCard {
    R e50, eur, sine, shift, strength, alpha, aspect, href, ratio, g0, tension;
};
struct Principal { J x,y,z; };
#include "tensor.glsl"
struct TensorJet { J x,y,z,s,t,u; };
struct Axes { M3 frame,spin; };
R nu, floor_pressure, rf, exponent, reference_pressure, slope0;
struct Spectrum { Axes basis; Principal p; };
struct Soil { TensorJet stress,h; J kappa,cap,minor,minimum; };
struct Overlay { TensorJet h; J minimum,stiffness,hard; bool refine; };
struct Problem { TensorJet stress,load; J kappa,cap,minor,weight; };
struct Evaluation { Spectrum trial; Principal stress,f; J kappa,cap,margin; bool plastic; };
struct Solution { R3 z; M3 inv; R scale; int branch; bool plastic; };

const int OPEN=0, LOW=1, HIGH=2, ONE_OPEN=3, ONE_HIGH=4, TWO_OPEN=5, RELEASED=6;
R4 values(TensorJet a0) { return R4(a0.x.x,a0.y.x,a0.z.x,a0.s.x); }
R3 values(Principal u) { return R3(u.x.x,u.y.x,u.z.x); }
Principal bind_derivatives(R3 x, M3 deriv)
{
    M3 r=transpose(deriv);
    return Principal(J(x.x,r[0]),J(x.y,r[1]),J(x.z,r[2]));
}
M3 derivatives(Principal x) { return transpose(M3(x.x.yzw,x.y.yzw,x.z.yzw)); }
#include "hardening_tensor.glsl"
J confinement(J b, HSCard mat)
{
    return raised((greater(b,scalar(floor_pressure))+scalar(mat.shift))/(reference_pressure+mat.shift),exponent);
}
J mean_factor(J a0, J b, HSCard mat)
{
    J hi=greater(a0,b),lo=lower(a0,b),first=greater(lo,scalar(floor_pressure));
    if (hi.x<=floor_pressure) return confinement(first,mat);
    J x=ratio(hi-first,first+scalar(mat.shift)), corr;
    // Integral of (1+x)^-m over a confinement interval. The limit m=1
    // is logarithmic. The short Taylor series avoids subtracting neighbours.
    R r=exponent;
    if (x.x<R(.0003)) {
        corr=scalar(1)+product(x,scalar(-r/2)+product(x,scalar(r*(r+1)/6)-r*(r+1)*(r+2)/24*x));
    } else {
        R t=log_plus(x.x), a=1-r;
        R val= a==0 ? t : exp_minus(a*t)/a;
        corr=ratio(J(val,exponential(a*t)*x.yzw/(1+x.x)),x);
    }
    if (lo.x>=floor_pressure) return ratio(confinement(first,mat),corr);
    return ratio(product(confinement(first,mat),hi-lo),first-lo+product(hi-first,corr));
}
J cap_radius(Principal p, HSCard mat)
{
    J mean=(p.x+p.y+p.z)/3;
    J d=(p.x-p.y+mat.alpha*(p.y-p.z))/mat.aspect;
    J shifted=mean+scalar(mat.shift);
    if (shifted.x==0 && d.x==0) return mean;
    return mean+ratio(squared(d),root(squared(shifted)+squared(d))+shifted);
}
J shear_history(J q, J b, HSCard mat)
{
    if (b.x+mat.shift<=0) return J(0);
    R coefficient=mat.g0>0 ? 2*mat.ratio/mat.eur : (2-rf)/mat.e50;
    J limit=mat.strength*(b+scalar(mat.shift));
    q=lower(q,limit);
    J a0=ratio(scalar(coefficient),scalar(1)-ratio(rf*q,limit))-scalar(2/mat.eur);
    return positive(ratio(product(q,a0),confinement(b,mat)));
}
J reset_memory(J d, inout J h, R threshold)
{
    if (abs(d.x)>128*EPS && abs(h.x)>threshold && d.x*h.x<0) {
        J factor=ratio(scalar(1),root(scalar(1)+h));
        h=J(0);
        return factor;
    }
    return scalar(1);
}
Overlay overlay(Soil old, TensorJet e, HSCard mat)
{
    J one=scalar(1);
    if (mat.g0==0) return Overlay(old.h,J(0),one,one,false);
    J mean=(e.x+e.y+e.z)/3;
    TensorJet dev=e;
    dev.x-=mean; dev.y-=mean; dev.z-=mean;
    J n=root(norm2(dev));
    R tiny=max(min(32*EPS,sqrt(EPS)*R(.1925)/slope0),128*EPS*sqrt(norm2(old.h).x));
    if (n.x<=tiny) {
        J g=root(R(1.5)*norm2(old.h));
        return Overlay(old.h,old.minimum,greater(one,ratio(scalar(mat.g0),squared(one+slope0*g))),
                       raised(old.minimum,1+mat.ratio),false);
    }
    TensorJet d=times(dev,ratio(one,n));
    Axes frame=history_frame(d,old.h);
    TensorJet dir=rotate_to_axes(frame,d), start=rotate_to_axes(frame,old.h);
    R tol=128*EPS*sqrt(norm2(old.h).x);
    J rx=reset_memory(dir.x,start.x,tol), ry=reset_memory(dir.y,start.y,tol);
    J rz=reset_memory(dir.z,start.z,tol);
    start.s=product(product(start.s,rx),ry);
    start.t=product(product(start.t,ry),rz);
    start.u=product(product(start.u,rx),rz);
    TensorJet end=add(start,times(dir,n));
    J g=projection(dir,start), t=projection(dir,end);
    J x=one+slope0*g, cut=scalar((sqrt(mat.g0)-1)/slope0);
    J stiff=one;
    if (g.x<cut.x) {
        if (t.x<=cut.x) stiff=ratio(scalar(mat.g0),product(x,one+slope0*t));
        else stiff=one+ratio(slope0*squared(cut-g),product(t-g,x));
    }
    J a0=lower(old.minimum,greater(one,ratio(scalar(mat.g0),squared(one+2*slope0*g))));
    J b=lower(a0,greater(one,ratio(scalar(mat.g0),squared(one+2*slope0*t))));
    return Overlay(restore(frame,end),b,stiff,raised(product(a0,b),R(.5)*(1+mat.ratio)),
                   a0.x>R(1.1)*b.x);
}
