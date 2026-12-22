from conan import ConanFile
from conan.tools.cmake import CMakeToolchain, CMake, cmake_layout, CMakeDeps
import os


class KratosRecipe(ConanFile):
    settings = "os", "compiler", "build_type", "arch"

    options = {"unity_build": ["ON", "OFF"]}
    default_options = {"unity_build": "OFF"}

    def layout(self):
        self.folders.build_folder_vars = ["settings.build_type", "options.unity_build"]
        cmake_layout(self)

    def requirements(self):
        self.requires("eigen/5.0.1")
        self.requires("zlib/1.4")
        self.requires("gtest/1.18.0") # This version of GTest is not used correctly in CMake yet.

    def build_requirements(self):
        self.tool_requires("cmake/3.31.12")
        self.tool_requires("ninja/1.13.2")

    def generate(self):
        deps = CMakeDeps(self)
        deps.generate()
        tc = CMakeToolchain(self)
        tc.variables["CMAKE_UNITY_BUILD"] = self.options.unity_build
        tc.generate()
