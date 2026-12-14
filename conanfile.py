from conan import ConanFile

class KratosRecipe(ConanFile):
    settings = "os", "compiler", "build_type", "arch"
    generators = "CMakeDeps"

    def build_requirements(self):
        self.tool_requires("cmake/3.31.12")
