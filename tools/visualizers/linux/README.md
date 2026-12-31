# MML Linux Visualizers

Complete deployment of MML mathematical visualizers for Linux.

## FLTK Visualizers (2D, Cross-platform)

Located in `FLTK/`

**Features:**
- Modern themed UI (Dark/Light theme toggle)
- Tokyo Night dark theme
- Teal/Emerald light theme
- Click 🌓 icon to toggle themes
- Standalone executables (no external dependencies except FLTK)

**Visualizers:**
- `MML_RealFunctionVisualizer_FLTK` - Plot 1D real functions
- `MML_ParametricCurve2D_Visualizer_FLTK` - 2D parametric curves
- `MML_ParticleVisualizer2D_FLTK` - 2D particle simulations
- `MML_VectorField2D_Visualizer_FLTK` - 2D vector fields

**Usage:**
```bash
sudo apt install libfltk1.3      # one time, or libfltk1.3t64 on Ubuntu 24.04
cd FLTK
./MML_RealFunctionVisualizer_FLTK
```

## Qt Visualizers (3D + 2D, OpenGL)

Located in `Qt/`

**Features:**
- Full 3D OpenGL rendering
- Interactive camera controls
- Self-contained deployment (bundled Qt 6.9.3 libraries)
- No Qt installation required
- ICU libraries included

**Visualizers (3D):**
- `MML_ParametricCurve3D_Visualizer` - 3D parametric curves
- `MML_ParticleVisualizer3D` - 3D particle simulations
- `MML_VectorField3D_Visualizer` - 3D vector fields
- `MML_ParametricSurface_Visualizer` - Parametric surfaces
- `MML_ScalarFunction3D_Visualizer` - 3D scalar functions
- `MML_RigidBodyMovement_Visualizer` - Rigid body motion

**Visualizers (2D):**
- `MML_RealFunctionVisualizer` - Plot 1D real functions
- `MML_ParametricCurve2D_Visualizer` - 2D parametric curves  
- `MML_ParticleVisualizer2D` - 2D particle simulations
- `MML_ScalarFunction2D_Visualizer` - 2D scalar function heatmaps
- `MML_VectorField2D_Visualizer` - 2D vector fields

**Dependencies (one-time install):**
```bash
sudo apt install libxkbcommon-x11-0 libxcb-xkb1 libxcb-cursor0 libopengl0 libglx0
```

**Usage:**
```bash
cd Qt
./run_MML_ParametricCurve3D_Visualizer.sh <datafile>
./run_MML_VectorField3D_Visualizer.sh <datafile>
```

## Example Data Files

Sample files are in the `data` folder of the MML_Visualizers repository.

## Build Information

- Built Dec 26, 2026 on Ubuntu 24.04, needs glibc 2.38 or later
- Qt visualizers: compiled with Qt 6.4.2, run with the bundled Qt 6.9.3 libraries
- Total size: ~70MB (including all Qt libraries)

