// Full six-component tensor algebra for HS and HS-Small. Each scalar
// carries three directional derivatives, so the two blocks of the 3D
// tangent follow the same implicit return as the plane-strain variant.
Sym component_slice(TensorJet x,int j)
{
    return Sym(R3(x.x[j],x.y[j],x.z[j]),R3(x.t[j],x.u[j],x.s[j]));
}
TensorJet lift(Sym x)
{
    return TensorJet(scalar(x.d.x),scalar(x.d.y),scalar(x.d.z),scalar(x.o.z),scalar(x.o.x),scalar(x.o.y));
}
TensorJet constant_tensor(TensorJet x) { return lift(component_slice(x,0)); }
TensorJet add(TensorJet x,TensorJet y)
{
    return TensorJet(x.x+y.x,x.y+y.y,x.z+y.z,x.s+y.s,x.t+y.t,x.u+y.u);
}
TensorJet times(TensorJet x,J k)
{
    return TensorJet(product(x.x,k),product(x.y,k),product(x.z,k),
                 product(x.s,k),product(x.t,k),product(x.u,k));
}
J norm2(TensorJet x)
{
    return squared(x.x)+squared(x.y)+squared(x.z)+2*(squared(x.s)+squared(x.t)+squared(x.u));
}
TensorJet elastic_tensor(TensorJet e)
{
    J shift=nu/(1-2*nu)*(e.x+e.y+e.z);
    return TensorJet((e.x+shift)/(1+nu),(e.y+shift)/(1+nu),(e.z+shift)/(1+nu),
                 e.s/(1+nu),e.t/(1+nu),e.u/(1+nu));
}

M3 spin_matrix(R3 r)
{
    return M3(R3(0,r.z,-r.y),R3(-r.z,0,r.x),R3(r.y,-r.x,0));
}
Axes moving_axes(TensorJet x,M3 frame,R3 ev,R tolerance)
{
    M3 spin=M3(0);
    R3 gap=R3(ev.y-ev.z,ev.x-ev.z,ev.x-ev.y);
    for (int j=0;j<3;++j) {
        Sym part=rotate_tensor(component_slice(x,1+j),frame);
        spin[j]=R3(gap.x>tolerance?part.o.x/gap.x:R(0),
                   gap.y>tolerance?-part.o.y/gap.y:R(0),
                   gap.z>tolerance?part.o.z/gap.z:R(0));
    }
    return Axes(frame,spin);
}
Axes history_frame(TensorJet d,TensorJet history)
{
    M3 frame;
    R3 ev=principal(component_slice(d,0),frame);
    // Diagonalize the restricted history within a repeated principal pair.
    // A nonzero trace-free direction cannot have a triple eigenvalue.
    R tol=128*EPS;
    if (min(ev.x-ev.y,ev.y-ev.z)<=tol) {
        Sym h=rotate_tensor(component_slice(history,0),frame);
        if (ev.x-ev.y<=tol && abs(h.o.z)>0)
            rotate_pair(h.d.x,h.d.y,h.o.z,h.o.y,h.o.x,frame[0],frame[1]);
        if (ev.y-ev.z<=tol && abs(h.o.x)>0)
            rotate_pair(h.d.y,h.d.z,h.o.x,h.o.z,h.o.y,frame[1],frame[2]);
    }
    return moving_axes(d,frame,ev,tol);
}
TensorJet transform_tensor(Axes axes,TensorJet x,bool back)
{
    M3 frame=axes.frame;
    M3 local=full(component_slice(x,0));
    if (!back) local=transpose(frame)*local*frame;
    TensorJet y;
    for (int j=0;j<4;++j) {
        M3 value=local;
        if (j>0) {
            M3 omega=spin_matrix(axes.spin[j-1]);
            M3 part=full(component_slice(x,j));
            M3 rate=omega*local-local*omega;
            value=back ? part+rate : transpose(frame)*part*frame-rate;
        }
        if (back) value=frame*value*transpose(frame);
        y.x[j]=value[0][0]; y.y[j]=value[1][1]; y.z[j]=value[2][2];
        y.s[j]=value[1][0]; y.t[j]=value[2][1]; y.u[j]=value[2][0];
    }
    return y;
}
TensorJet rotate_to_axes(Axes frame,TensorJet x) { return transform_tensor(frame,x,false); }
TensorJet restore(Axes frame,TensorJet x) { return transform_tensor(frame,x,true); }
TensorJet restore(Spectrum s,Principal p)
{
    return restore(s.basis,TensorJet(p.x,p.y,p.z,J(0),J(0),J(0)));
}
Spectrum spectrum(TensorJet x)
{
    M3 frame;
    R3 ev=principal(component_slice(x,0),frame);
    Axes axes=moving_axes(x,frame,ev,8*EPS*largest(ev));
    M3 deriv;
    for (int j=0;j<3;++j) deriv[j]=rotate_tensor(component_slice(x,j+1),frame).d;
    return Spectrum(axes,bind_derivatives(ev,deriv));
}
// The spin of a repeated pair is undefined and moving_axes drops it. After a plastic
// return both stresses of the pair stay equal, so its trial shear rate must vanish.
// At a hydrostatic trial stress all three directions are free. Keep the elastic rate.
TensorJet remove_tied_shear(Spectrum trial,TensorJet x)
{
    R3 ev=R3(trial.p.x.x,trial.p.y.x,trial.p.z.x);
    R tol=8*EPS*largest(ev);
    bool upper=ev.x-ev.y<=tol, lower=ev.y-ev.z<=tol;
    TensorJet rate=lift(Sym(R3(0),R3(0)));
    if (upper==lower) return rate;
    M3 frame=trial.basis.frame;
    for (int j=1;j<4;++j) {
        Sym part=rotate_tensor(component_slice(x,j),frame);
        part=Sym(R3(0),R3(lower?-part.o.x:R(0),0,upper?-part.o.z:R(0)));
        part=rotate_tensor(part,transpose(frame));
        rate.x[j]=part.d.x; rate.y[j]=part.d.y; rate.z[j]=part.d.z;
        rate.s[j]=part.o.z; rate.t[j]=part.o.x; rate.u[j]=part.o.y;
    }
    return rate;
}
R frobenius(M3 x,M3 y) { return dot(x[0],y[0])+dot(x[1],y[1])+dot(x[2],y[2]); }
J projection(TensorJet d,TensorJet history)
{
    M3 D=full(component_slice(d,0)),H=full(component_slice(history,0));
    M3 base=D*H;
    J result;
    result.x=3*frobenius(base,base);
    for (int j=1;j<4;++j) {
        M3 rate=full(component_slice(d,j))*H+D*full(component_slice(history,j));
        result[j]=6*frobenius(base,rate);
    }
    return root(result);
}
