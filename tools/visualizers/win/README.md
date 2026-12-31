# MML Visualizers for Windows

Ready-built programs for Windows 10 and 11, 64-bit.

| Folder | Programs | Needs |
|---|---|---|
| `Qt/` | 11, all in one folder with the Qt DLLs | Visual C++ Redistributable |
| `FLTK/` | 4 for 2D data, one file each | Visual C++ Redistributable |
| `WPF/` | 12, one folder each | .NET 8 Desktop Runtime |

`mmlviz.exe open <file>` starts the program that fits the file: from `FLTK` for most 2D data, otherwise from `WPF`,
then `Qt`. `MML_Launcher.exe` uses only the WPF programs; `register_mml.ps1 -CurrentUser` makes Windows open `.mml` files with it.

Start a program with one or more data files, or open a file with its Load button:

```powershell
.\Qt\MML_RealFunctionVisualizer.exe function.mml
.\WPF\MML_WorldVisualizer\MML_WorldVisualizer.exe scene.mmlworld
```

Sample files are in the `data` folder of the MML_Visualizers repository.

## Where they come from

These are copies of the programs in `visualizers/win` of the MML_Visualizers repository, where they are built.
