from conan import ConanFile
from conan.tools.cmake import CMake, cmake_layout
import os


class KratosRecipe(ConanFile):
    settings = "os", "compiler", "build_type", "arch"
    generators = "CMakeDeps", "CMakeToolchain"

    def layout(self):
        cmake_layout(self)

    def build_requirements(self):
        self.tool_requires("cmake/3.31.12")

    def build(self):
        cmake = CMake(self)

        install_prefix = os.path.join(
            self.source_folder, "bin", str(self.settings.build_type)
        )
        cmake.configure(variables={"CMAKE_INSTALL_PREFIX": install_prefix})
        cmake.build()
        # Build and install are separate steps, since unity builds do not work when one cmake command does both
        cmake.install()
