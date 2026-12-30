struct Sym { R3 d, o; };
R sum3(R3 x) { return x.x+x.y+x.z; }
R largest(R3 x) { return max(abs(x.x),max(abs(x.y),abs(x.z))); }
M3 full(Sym x)
{
    return M3(R3(x.d.x,x.o.z,x.o.y),R3(x.o.z,x.d.y,x.o.x),R3(x.o.y,x.o.x,x.d.z));
}
Sym rotate_tensor(Sym x, M3 basis)
{
    M3 t=transpose(basis)*full(x)*basis;
    return Sym(R3(t[0][0],t[1][1],t[2][2]),R3(t[2][1],t[2][0],t[1][0]));
}
void rotate_pair(inout R a0, inout R b, inout R ab, inout R ac, inout R bc, inout R3 x, inout R3 y)
{
    R diff=(b-a0)*R(.5);
    // A repeated principal strain can leave an extremely small pair in
    // the history tensor. Normalize before squaring to avoid underflow.
    R scale=max(abs(diff),abs(ab));
    R value=ab/scale;
    diff/=scale;
    R t=value/(diff+(diff<0?-1:1)*sqrt(diff*diff+value*value));
    R co=1/sqrt(1+t*t), si=co*t;
    a0-=t*ab;
    b+=t*ab;
    ab=0;
    R temp=co*ac-si*bc;
    bc=si*ac+co*bc;
    ac=temp;
    R3 old=x;
    x=co*x-si*y;
    y=si*old+co*y;
}
void order_pair(inout R x, inout R y, inout R3 u, inout R3 b)
{
    if (x<y) {
        R t=x; x=y; y=t;
        R3 swap=u; u=b; b=swap;
    }
}
R3 principal(Sym s, out M3 axes)
{
    axes=M3(1);
    R tol=EPS*max(largest(s.d),largest(s.o))*R(.25);
    for (int k=0; k<14; ++k) {
        R xy=abs(s.o.z), xz=abs(s.o.y), yz=abs(s.o.x);
        if (max(xy,max(xz,yz))<=tol) break;
        if (xy>=xz && xy>=yz) rotate_pair(s.d.x,s.d.y,s.o.z,s.o.y,s.o.x,axes[0],axes[1]);
        else if (xz>=yz) rotate_pair(s.d.x,s.d.z,s.o.y,s.o.z,s.o.x,axes[0],axes[2]);
        else rotate_pair(s.d.y,s.d.z,s.o.x,s.o.z,s.o.y,axes[1],axes[2]);
    }
    order_pair(s.d.x,s.d.y,axes[0],axes[1]);
    order_pair(s.d.y,s.d.z,axes[1],axes[2]);
    order_pair(s.d.x,s.d.y,axes[0],axes[1]);
    return s.d;
}
