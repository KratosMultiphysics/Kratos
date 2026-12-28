'''
Data container:

Here, the array for the different problems are allocated

For instance: 
1. Heat must contain V, T, volumetric flux, and surface flux,  
2. Fluid the one indicated on the problem
'''
# Note: import path to be fixed once the location of the package is decided
from problem_variables import PHYSICS_VARIABLES, Buffer, VariableType_Buffer


class DataContainer():

    def __init__(self, physics_list, mesh_manager, utilities):
        #This emulates the design of c++(aprioir we know which variables are allocated within the class)
        self._DeclareAttributes()

        # The MeshManager must be built first: it gives the number of nodes of every physics (and dim)
        self.dim        = mesh_manager.dim

        #data stores all the variable values for all the physics solved here
        self.data       = self._AllocateDeclaredVariables(physics_list, mesh_manager, utilities)

    def GetVariableData(self, physics, variable, buffer=Buffer.BASE):
        return self.data[self._GetKey(physics, variable)][buffer]

    def HasVariable(self, physics, variable):
        return self._GetKey(physics, variable) in self.data

    def SwapBuffers(self, physics, variable, buffer_a, buffer_b):
        # Exchanges two references (like swapping pointers in C++): no data is copied
        buffers                              = self.data[self._GetKey(physics, variable)]
        buffers[buffer_a], buffers[buffer_b] = buffers[buffer_b], buffers[buffer_a]

    def _AllocateDeclaredVariables(self, physics_list, mesh_manager, utilities):
        # Every physics gets its own arrays: the key is (physics, variable name), nothing is shared between physics
        data = {}    # (Physics, variable name) -> {Buffer -> array}
        for physics in physics_list:
            n_nodes = mesh_manager.GetMesh(physics).n_nodes    # arrays as long as the mesh of this physics
            for declaration in PHYSICS_VARIABLES[physics]:
                key = self._GetKey(physics, declaration.kratos_variable)
                if key in data:
                    raise ValueError(f"Variable '{key[1]}' is declared twice in '{physics.name}'.")
                data[key] = self._AllocateBuffers(declaration, n_nodes, utilities)
        return data

    def _AllocateBuffers(self, declaration, n_nodes, utilities):
        shape = (n_nodes,) if declaration.rank == "scalar" else (n_nodes, self.dim)
        #If explicit then we have to allcoate for the RHS, old, new and base.
        # Note that the float size (float32/float64) is the one of the JSON, given by the utilities
        return {buffer: utilities.AllocateFloatArray(shape) for buffer in VariableType_Buffer[declaration.role]}

    def _GetKey(self, physics, variable):
        # Two-part key: (physics, variable name). The variable may be given as KM.TEMPERATURE or "TEMPERATURE"
        return (physics, variable if isinstance(variable, str) else variable.Name())

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.dim        = None    # int: 2 or 3 (from the MeshManager)
        self.data       = None    # dict: (Physics, variable name) -> {Buffer -> array}