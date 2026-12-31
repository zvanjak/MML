# Microsoft DirectX Notices

The Windows Qt programs come with three Microsoft DLLs. `windeployqt` copies them because
`Qt6Gui.dll` can load them for Direct3D rendering. MML Visualizers draw with OpenGL and do not call
them directly.

| File | Version | Component | License |
|---|---|---|---|
| `D3Dcompiler_47.dll` | 6.3.9600.16384 | Direct3D HLSL Compiler for Redistribution | Microsoft Software License Terms of the Windows SDK |
| `dxcompiler.dll` | 1.9.2602.17 | DirectX Shader Compiler | LLVM Release License, with parts under the MIT License; Microsoft's binary package also carries the Microsoft DirectX Shader Compiler terms |
| `dxil.dll` | 1.9.2602.17 | DirectX Shader Compiler, DXIL validator | same as `dxcompiler.dll` |

Copyright (c) Microsoft Corporation. All rights reserved.

These files stay under their own licenses and are not relicensed by MML Visualizers. They are
included unmodified, only as part of the Windows Qt programs, and may not be passed on separately.

## Sources

- `D3Dcompiler_47.dll` is a redistributable file of the Windows SDK (folder `Redist\D3D`). Its terms
  come with the SDK: https://developer.microsoft.com/windows/downloads/windows-sdk/
- `dxcompiler.dll` and `dxil.dll`: https://github.com/microsoft/DirectXShaderCompiler. Microsoft
  publishes the same version as the NuGet package Microsoft.Direct3D.DXC 1.9.2602.17, which lists both
  DLLs as distributable. The license texts below and the full Microsoft terms in
  `Microsoft-DirectX-Shader-Compiler-LICENSE.txt` are the ones in that package.

## Required Release Check

When the Qt or Windows SDK version on the build machine changes, compare the versions above with the
shipped files, and take the license texts again from the matching package.

## LLVM Release License

```text
==============================================================================
LLVM Release License
==============================================================================
University of Illinois/NCSA
Open Source License

Copyright (c) 2003-2015 University of Illinois at Urbana-Champaign.
All rights reserved.

Developed by:

    LLVM Team

    University of Illinois at Urbana-Champaign

    http://llvm.org

Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the "Software"), to deal with
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to do
so, subject to the following conditions:

    * Redistributions of source code must retain the above copyright notice,
      this list of conditions and the following disclaimers.

    * Redistributions in binary form must reproduce the above copyright notice,
      this list of conditions and the following disclaimers in the
      documentation and/or other materials provided with the distribution.

    * Neither the names of the LLVM Team, University of Illinois at
      Urbana-Champaign, nor the names of its contributors may be used to
      endorse or promote products derived from this Software without specific
      prior written permission.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS
FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.  IN NO EVENT SHALL THE
CONTRIBUTORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS WITH THE
SOFTWARE.
```

## MIT License

```text
Copyright (c) Microsoft Corporation.

MIT License

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED *AS IS*, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
