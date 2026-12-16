from conan import ConanFile
from conan.tools.cmake import CMake, cmake_layout
import os


class KratosRecipe(ConanFile):
    settings = "os", "compiler", "build_type", "arch"
    generators = "CMakeDeps", "CMakeToolchain"

    def layout(self):
        cmake_layout(self)

    def requirements(self):
        self.requires("eigen/5.0.1")
        self.requires("zlib/1.4")
        self.requires("gtest/1.18.0")

    def build_requirements(self):
        self.tool_requires("cmake/3.31.12")
        self.tool_requires("ninja/1.13.2")

    def build(self):
        cmake = CMake(self)

        install_prefix = os.path.join(
            self.source_folder, "bin", str(self.settings.build_type)
        )
        cmake.configure(variables={"CMAKE_INSTALL_PREFIX": install_prefix})
        cmake.build()
