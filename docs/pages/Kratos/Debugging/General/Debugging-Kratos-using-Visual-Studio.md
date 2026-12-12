---
title: Debugging Kratos using Visual Studio
keywords: 
tags: [Debugging-Kratos-using-Visual-Studio.md]
sidebar: kratos_debugging
summary: 
---

# Debugging Kratos using Visual Studio
Visual Studio launches `python.exe` to run your script. The native debugger stops at C++ breakpoints when Python calls into Kratos. To step through Python code as well, see [Cross debugging Python and C++](How-to-cross-debug-Kratos-under-Windows.html).

## Required software
* Visual Studio 2022 (see [Windows installation](../../For_Users/How_To_Get_Kratos/Compilation.html#windows-installation)) for debugging C++
* Boost libraries in debug mode.

## Preparing the environment 

Build and install Kratos in `Debug` or `FullDebug` mode, using a separate directory from your `Release` build. Select the same debug configuration in Visual Studio.

![](https://user-images.githubusercontent.com/1935791/35916965-859b3fe8-0c0c-11e8-867a-46a0f8f62f69.png)


In __Solution Explorer__, right-click the __Kratos__ project and select __Properties__ → __Debugging__.

![](https://user-images.githubusercontent.com/1935791/35917027-d5f36934-0c0c-11e8-8730-943ac6aeb213.png)

Set the following properties for the __Local Windows Debugger__.

- __Command__ — Full path to the Python interpreter used to configure Kratos, for example `C:\Python312\python.exe`.
- __Command Arguments__ — `MainKratos.py`.
- __Working Directory__ — Folder containing the script, for example `C:\MyExamples\DebugKratos`.
- __Debugger Type__ — __Native Only__.

In __Environment__, enter one variable per line. Replace `C:\Kratos\bin\Debug` with the installation directory that contains both `KratosMultiphysics` and `libs` for your configuration.

```text
PATH=C:\Kratos\bin\Debug\libs;%PATH%
PYTHONPATH=C:\Kratos\bin\Debug
```

The selected interpreter searches `PYTHONPATH` for the `KratosMultiphysics` package. When imported, the package adds the sibling `libs` directory to Python's search path for the `Kratos` extension and uses `PATH` to locate its DLL dependencies on Windows.

## Debugging

To check the setup, save this example as `MainKratos.py` in an empty working directory.

```python
import sys
import KratosMultiphysics as KM
import Kratos

print(sys.executable)
print(KM.__file__)
print(Kratos.__file__)

model = KM.Model()
model.CreateModelPart("Main")
```

Set a breakpoint inside `Kratos::Model::CreateModelPart` in `kratos/containers/model.cpp`. Right-click the __Kratos__ project and select __Debug__ → __Start New Instance__.

![](https://user-images.githubusercontent.com/1935791/35917255-bec136c8-0c0d-11e8-90ce-389c384cad57.png)

For the paths above, the console should show `C:\Python312\python.exe`, `C:\Kratos\bin\Debug\KratosMultiphysics\__init__.py` and a `.pyd` file under `C:\Kratos\bin\Debug\libs`. If either module comes from another installation, check the environment settings for the active configuration.

At the breakpoint, check that `ModelPartName` is `"Main"` and press __F10__ to step through the C++ code. You can also set breakpoints in the applications and components your script calls.

If you encounter a problem, [open an issue on GitHub](https://github.com/KratosMultiphysics/Kratos/issues).
