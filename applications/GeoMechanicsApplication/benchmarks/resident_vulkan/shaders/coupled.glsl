// Backward Euler in saturated porous media, Biot coefficient one.
// WATER_PRESSURE is negative in compression, as in Kratos. Rate rows are
// multiplied by dt. Drained rows give the integrated flux reaction.
R4 axis_B(R3 derivative,int k,R circumferential)
{
    return k==0 ? R4(derivative.x,0,circumferential,derivative.y) :
                  R4(0,derivative.y,0,derivative.x);
}
R axis_stiffness(int offset,R4 left,R4 right)
{
    R value=0;
    for (int j=0;j<4;++j) {
        int b=offset+4*j;
        value+=left[j]*dot(R4(v[b],v[b+1],v[b+2],v[b+3]),right);
    }
    return value;
}
R divergence_weight(int g,int ip,int j)
{
    return grad(g,j/m.dim)[j%m.dim]+(j%m.dim==0?hoop(g,ip,j/m.dim):R(0));
}
R continuity(int e,int pressure_node,bool tangent)
{
    int mat=ids[e+MAT], n=ids[e+BINDEX], solid=n*m.dim;
    int map=ids[e+MAP]+(solid+pressure_node)*ids[e+ND];
    R scale=v[mat+PRESSURE_SCALE], compress=v[mat+COMPRESS];
    R dt=v[m.stage_data+PARAMS*ids[STAGE]+5]*frac();
    R result=0;
    for (int q=0;q<ids[e+NQ];++q) {
        int g=geo(e,q), ip=ids[e+IP]+q;
        int pg=pressure_geometry(e,g);
        R ni=shape(pg,pressure_node), w=v[g]*scale;
        R3 gi=grad(pg,pressure_node);
        R div=0, total=0;
        for (int j=0;j<solid;++j) {
            int col=equation(e,j);
            R b=divergence_weight(g,ip,j);
            div+=b*v[m.trial+col];
            total+=b*(v[m.u+col]+v[m.trial+col]);
            if (tangent && flags(col)==0) v[m.matrix+ids[map+j]]+=w*ni*b;
        }
        R factor=v[mat+K_CHANGE]>0?exponential(v[mat+K_CHANGE]*exp_minus(total)):R(1);
        R3 flux_coefficient=dt*factor*gi*load3(mat+FLOW_X);
        R local_residual=ni*div;
        for (int j=0;j<pressure_nodes(e);++j) {
            int col=equation(e,solid+j);
            R dp=v[m.trial+col], storage=compress*ni*shape(pg,j);
            R conductance=dot(flux_coefficient,grad(pg,j));
            local_residual-=storage*dp+conductance*(v[m.u+col]+dp);
            if (tangent && flags(col)==0) v[m.matrix+ids[map+solid+j]]-=w*(storage+conductance);
        }
        result+=w*local_residual;
    }
    return result;
}
R pore_force(int e,int r,int g,int ip,int map,bool begin,bool tangent)
{
    int n=ids[e+BINDEX], offset=(begin?m.u:m.trial);
    R result=0;
    R weight=v[g]*divergence_weight(g,ip,r);
    int pg=pressure_geometry(e,g);
    for (int j=0;j<pressure_nodes(e);++j) {
        int k=m.dim*n+j, col=equation(e,k);
        R coupling=weight*shape(pg,j);
        result+=coupling*v[offset+col];
        if (tangent && flags(col)==0) v[m.matrix+ids[map+k]]+=coupling;
    }
    return result;
}
