# OpenGL And Platform Graphics Notices

MML Visualizers Qt releases use OpenGL through Qt OpenGL Widgets and platform OpenGL/GLU support.

## Components

Current platform handling links or relies on:

- Windows: `opengl32` and `glu32` system libraries.
- macOS: the platform OpenGL framework.
- Linux: OpenGL/GLU libraries discovered by CMake and Qt OpenGL Widgets.

The Windows Qt programs also come with `opengl32sw.dll`, the Mesa llvmpipe software renderer (Mesa
11.2.2) from the Qt binary packages. Qt can use it when a computer has no working OpenGL driver.

## License

OpenGL implementations, GLU libraries, GPU drivers, and platform graphics frameworks are supplied by
operating-system vendors, GPU vendors, package managers, or system distributions. Those components
remain under their own licenses and are not relicensed by MML Visualizers.

### Mesa (`opengl32sw.dll`)

Mesa is available under the MIT License. Qt lists the complete notices for this file, including the
Khronos Group and Boost Software License parts, at
https://doc.qt.io/qt-6/qt-attribution-llvmpipe.html

```text
Copyright (C) 1999-2007 Brian Paul All Rights Reserved.

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
associated documentation files (the "Software"), to deal in the Software without restriction,
including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so,
subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial
portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT
LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN
NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
```

## Required Release Check

Most OpenGL/GLU dependencies are system-provided and are not redistributed in MML Visualizers
archives. If an artifact bundles Mesa, GLU, ANGLE, GPU driver components, or other graphics support
libraries, include the exact upstream license and notice files for those redistributed components.
