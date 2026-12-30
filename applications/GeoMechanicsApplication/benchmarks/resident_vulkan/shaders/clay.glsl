// Compression-positive tensors, physical tensor shear. One integration
// point owns all its history and differentiated substeps.
#include "tensor.glsl"
Sym zero_tensor() { return Sym(R3(0),R3(0)); }
Sym add_tensor(Sym x, Sym y) { return Sym(x.d+y.d,x.o+y.o); }
Sym minus_tensor(Sym x, Sym y) { return Sym(x.d-y.d,x.o-y.o); }
Sym scale_tensor(R k, Sym x) { return Sym(k*x.d,k*x.o); }
Sym deviator(Sym x) { return Sym(x.d-sum3(x.d)/3,x.o); }
R contract(Sym x, Sym y) { return dot(x.d,y.d)+2*dot(x.o,y.o); }
R mises(Sym x) { return sqrt(R(1.5)*contract(x,x)); }
Sym strain_column(int j, R fraction)
{
    Sym b=zero_tensor();
    if (m.dim==2 && j==2+m.axis) b.o.z=fraction/2;
    else if (j<3) b.d[j]=fraction;
    else b.o[j-3]=fraction/2;
    return b;
}
Sym strain_increment(int e, int i)
{
    int g=geo(e,i-ids[e+IP]);
    Sym strain=zero_tensor();
    for (int j=0; j<ids[e+BINDEX]; ++j) {
        R3 b=grad(g,j),d=motion(e,j,m.trial);
        strain.d-=d*b;
        strain.d.z-=d.x*hoop(g,i,j);
        strain.o-=R(.5)*(d.yzx*b.zxy+d.zxy*b.yzx);
    }
    return strain;
}
void save_clay(int i, Sym change, Sym stress, R cap, R volume, R dt, Sym derivative[6])
{
    int next=state(i,1), prev=state(i,0);
    store3(next,stress.d);
    store3(next+3,stress.o);
    v[next+6]=v[prev+6]+volume;
    v[next+7]=cap;
    v[next+8]=v[prev+8]+dt;
    store3(m.change+6*i,change.d);
    store3(m.change+6*i+3,change.o);
    if (with_tangent()) {
        int w=tangent_size();
        for (int j=0; j<w; ++j) {
            Sym t=derivative[j];
            if (!finite_number(sum3(t.d)+sum3(t.o))) { ids[m.invalid+i]=1; return; }
            for (int r=0; r<w; ++r) {
                R x=0;
                if (r<m.dim+m.axis) x=t.d[r];
                else x=m.dim==2?t.o.z:t.o[r-3];
                v[m.tangent+i*w*w+r*w+j]=x;
            }
        }
    }
    ids[m.invalid+i]=(cap>0 && sum3(stress.d)>0 && finite_number(sum3(stress.d)+sum3(stress.o)+cap))?0:1;
}
