# WPF programs for Windows

12 programs, one folder each. They need the
[.NET 8 Desktop Runtime](https://dotnet.microsoft.com/download/dotnet/8.0). Keep the files of a folder
together: the program needs the DLL and JSON files next to it.

There is one for each kind of data that the Qt programs show, and `MML_WorldVisualizer` for scenes
(`.mmlworld`, described in `docs/visualizers/MML_WorldVisualizer.md`).

```powershell
.\MML_ParametricCurve3D_Visualizer\MML_ParametricCurve3D_Visualizer.exe curve1.mml curve2.mml
```

Sample files are in the `data` folder of the MML_Visualizers repository.
