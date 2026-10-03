# Code for the essays

This branch holds the code behind the essays on the `main` branch. It shares no history with the
site.

| Directory | Essays |
| --- | --- |
| `finite-model-theory/` | Colour Refinement and Two-Variable Logic; Bisimulation and Modal Logic |
| `fast-matmul/` | Analysis and Implementation of the 9/4 Bound |

The generic coinduction code (bisimulation, rational trees) lives in
[tree-algorithms](https://github.com/HanielUlises/tree-algorithms). Each directory builds on its
own with CMake; see its README.
