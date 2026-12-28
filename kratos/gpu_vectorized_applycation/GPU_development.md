This developemnt is to create a base class upon we can construct any GPU vectorized epxlicit solver.
The aim is to construct a very clean code and scalable. More precisely, the idea is to construct a ,multiphysic GPU based solver.


Rules for coding:

1. Name functions, the name must indicate the function's capabiltiies : ComputeRHS(Computes the RHS terms of the explicit equation)

2. Coding style: We keep the same inline for the equal in 
consecutive "=" use o the equal sign(=)

....        = .....
..          = ....

3. As done in c++, we define at the bottom all the attributes of a class

class Object():
    __init__()
    method_one
    method_...

    #Here must be declared all(no exeptions)
    self.attribute_one

4. For clarity, we may distribute in many files(which is ok!). That is we will have a modular-like development so we can inherit easily relevant functions, such as stabilization terms, coupling strategy, time integrators, etc. 

Outside from the stated fucntionalities, please ask, do not may assumptions

So far, I have two GPU developments, thermal and fluid solver. So we have to be able to construct a base class such as both can be easily derived from the present base classes development.  

Classes as base implement RN

1. Time integrator: must the the TVD from RK 2 to 4
2. Buffer: this where we store te data. Now in C++ a buffer is std::array<T>(size)() buffer_name. I thik better is DataContainer since it has all the data.

Class to define:
1. input/output wirter
2. Algorithassmebler(i think this is the Vectorized solver): overall, the simulation in these cases are similar... Computation of RHS(many terms here) + Addition of Stabilizer
3. CouplingManager(this and empty)
4. Stabilizer: as default we will have triangels(linear shape and test function) all is a fully Garleking approach. Then we need for advection a stabilizer of ever for pressure in hydrodynamics problems.
5. LinearSolver: For Poisson-like equation we need to implement this(for now, since we solve only )
6. Potential modules we cna create  