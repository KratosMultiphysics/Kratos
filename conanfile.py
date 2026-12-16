from conan import ConanFile
from conan.tools.cmake import CMakeToolchain, CMake, cmake_layout, CMakeDeps
import os


class KratosRecipe(ConanFile):
    settings = "os", "compiler", "build_type", "arch"

    options = {"unity_build": [True, False]}
    default_options = {"unity_build": False}

    def layout(self):
        cmake_layout(self)
        if self.options.unity_build:
            build_dir = self.folders.build + "-Unity"
            self.folders.generators = os.path.join(build_dir, "generators")
            self.folders.build = build_dir

    def requirements(self):
        self.requires("eigen/5.0.1")
        self.requires("zlib/1.4")
        self.requires("gtest/1.18.0")

    def build_requirements(self):
        self.tool_requires("cmake/3.31.12")
        self.tool_requires("ninja/1.13.2")

    def generate(self):
        deps = CMakeDeps(self)
        deps.generate()
        tc = CMakeToolchain(self)
        tc.variables["CMAKE_UNITY_BUILD"] = self.options.unity_build
        tc.generate()
