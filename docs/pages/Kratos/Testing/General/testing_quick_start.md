---
title: Testing Quick Start
keywords: 
tags: [Testing Test Cpp_Tests Python_Tests Quick Start]
sidebar: kratos_testing
summary: 
---

Kratos includes multiple layers of integrated testing to ensure functional correctness and maintain code stability, even after modifications by collaborators.

This section provides a concise overview of the test structure, key features, and usage guidelines.

## Running Tests

This section outlines the steps to execute various Kratos tests and describes the available options for configuring test runs.

- [Cpp Tests](#cpp-tests)
- [Python Tests](#python-tests)

### CPP Tests

There are several ways to run the different cpp level tests in Kratos:

- [Direct Execution](#direct-execution)
- [Debugging](#debugging)
- [Python Launcher](#python-launcher-for-cpp)

#### Direct Execution

The simplest way to run a test is by executing it directly from the corresponding binary file. You can locate the test binaries in the following directory:
`kratos/bin/[Release|Debug|FullDebug]/test`.

The available binaries may vary depending on the applications and components you have compiled.

For example, compiling the `FluidDynamicsApplication`, `MappingApplication`, and `TrilinosApplication` with MPI support enabled will generate the following binaries:

```console
$ ls -la
-rwxr-xr-x 1 user group 60834304 Jun 13 09:56 KratosCoreTest
-rwxr-xr-x 1 user group 10199936 Jun 13 09:56 KratosFluidDynamicsCoreTest
-rwxr-xr-x 1 user group  4140904 Jun 13 09:57 KratosMappingCoreTest
-rwxr-xr-x 1 user group  2633736 Jun 13 09:57 KratosMappingMPICoreTest
-rwxr-xr-x 1 user group  2344424 Jun 13 09:57 KratosMeshMovingCoreTest
-rwxr-xr-x 1 user group  8239136 Jun 13 09:56 KratosMPICoreTest
-rwxr-xr-x 1 user group  4928160 Jun 13 09:56 KratosTrilinosCoreTest
```

To run serial tests (those without MPI in the name), use the following command:

```console
./KratosCoreTest
```

For MPI-based tests, execute them by invoking the binary through the MPI wrapper:

```console
mpiexec -np [N] ./KratosMPICoreTest
```

These commands will produce an output similar to the following:

```console
[==========] Running 1495 tests from 10 test suites.
[----------] Global test environment set-up.
[----------] 936 tests from KratosCoreFastSuite
[ RUN      ] KratosCoreFastSuite.ConstitutiveLawHasMethods
[       OK ] KratosCoreFastSuite.ConstitutiveLawHasMethods (1 ms)
...
[----------] Global test environment tear-down
[==========] 1495 tests from 10 test suites ran. (379719 ms total)
[  PASSED  ] 1488 tests.
```

Several options are available to give you greater control over which tests within a suite are executed, what information is displayed, and to customize the test run according to your needs. For a full list of options, refer to the  [Running Test Programs: Advanced Options](https://google.github.io/googletest/advanced.html#running-test-programs-advanced-options) documentation.

Below is a summary of commonly used options in Kratos:

- **--gtest_list_tests**: Displays the list of available tests in the binary.
- **--gtest_filter=\***: Runs only a specified subset of tests.
- **--gtest_repeat=N**: Repeats the selected tests multiple times (useful for detecting race conditions).
- **--gtest_shuffle**: Randomizes the execution order of tests. When combined with `--gtest_repeat`, each repetition runs in a different order.
- **--gtest_brief=N**: Adjusts the verbosity of the output.

#### Debugging

If your IDE starts `run_cpp_tests.py`, Python launches each C++ test executable in a separate process. A debugger attached only to Python will miss breakpoints in the C++ tests.

Build the tests with debug symbols, for example in `Debug` mode with `KRATOS_BUILD_TESTING=ON`. From the directory containing the executable (`bin/Debug/test` for this build), run a single test.

```console
./KratosCoreTest --gtest_filter="KratosCoreFastSuite.Array1DTest"
```

Check that GoogleTest ran exactly one test. If the filter matches nothing, use `./KratosCoreTest --gtest_list_tests` to find the suite and test names.

1. Set a breakpoint on `KRATOS_EXPECT_TRUE(arr1 == arr2);` in [test_array_1d.cpp](https://github.com/KratosMultiphysics/Kratos/blob/master/kratos/tests/cpp_tests/containers/test_array_1d.cpp).
2. In your C++ debugger, select the same `KratosCoreTest` executable and pass `--gtest_filter=KratosCoreFastSuite.Array1DTest` as the program argument. Check that the debugger loads the symbols from that build.
3. Start debugging. When execution stops at the breakpoint, inspect `arr1`, then continue to let the test finish.

If you use the Python launcher, make sure your IDE imports `KratosMultiphysics` from the same build (here, `bin/Debug`). Attach your C++ debugger to the child process that runs your test. In Visual Studio, choose **Debug > Attach to Process**, select `KratosCoreTest.exe` for this example and enable native code debugging. If the test finishes before you can attach, launch the executable directly under the debugger as described above.

#### Python Launcher for Cpp

You may also run the tests through the python launcher located in `../bin/Release/KratosMultiphysics/testing`. For cpp tests there are two variants that you may use:

- run_cpp_tests.py: To run the serial tests
- run_cpp_mpi_tests.py: To run the distributed tests

### Python Tests

There are three main methods to run python tests:

- [Direct Execution of the Test](#direct-execution-test)
- [Direct Execution of the Suite](#direct-execution-suite)
- [Python Launcher](#python-launcher-for-python)

#### Direct Execution Test

every python test can be treated as a individual python script that executes the given Kratos feature being evaluated. For example:

```Python
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestControllers(KratosUnittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.model = KM.Model()
        cls.model_part = cls.model.CreateModelPart("test")

    def setUp(self) -> None:
        self.model_part.ProcessInfo[KM.STEP] = 0
        self.model_part.ProcessInfo[KM.TIME] = 0

    def test_TemporalControllerStep(self):
        params = KM.Parameters("""{
            "model_part_name"     : "test",
            "output_control_type" : "step",
            "output_interval"     : 3
        }""")

        # testing from start
        controller = KM.OutputController(self.model, params)
        for _ in range(100):
            self.model_part.ProcessInfo[KM.STEP] += 1
            self.assertEqual(controller.Evaluate(), self.model_part.ProcessInfo[KM.STEP] % 3 == 0)
            controller.Update()

        # testing for restart
        self.model_part.ProcessInfo[KM.STEP] = 99
        controller = KM.OutputController(self.model, params)
        for _ in range(100):
            self.model_part.ProcessInfo[KM.STEP] += 1
            self.assertEqual(controller.Evaluate(), self.model_part.ProcessInfo[KM.STEP] % 3 == 0)
            controller.Update()

if __name__ == "__main__":
    KratosUnittest.main()
```

The `KratosUnittest.main()` method will ensure that the script can be launch as stand alone python script. Note that the deveoper of the test may choose not to provide this method for several reasons which means that the tests file in particular is not ment to be executed separately.

```bash
python test_controlers.py
```

#### Direct Execution Suite

Python tests are organized in suits inside the test_[ApplicationName].py file. In order to run a suite with all the tests, you may execute this file as stand alone script:

```bash
python test_KratosCore.py
```

#### Python Launcher for Python

You may also run the tests through the python launcher located in `../bin/Release/KratosMultiphysics/testing`. For python tests there are two variants that you may use:

- run_python_tests.py: To run the serial tests
- run_python_mpi_tests.py: To run the distributed tests


