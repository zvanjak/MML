# MML Object Persistence

This guide documents the MML object-persistence framework implemented under
`mml/tools/persistence/`. It covers the durable `.mmlj` JSON and `.mmlb` binary
formats and count-prefixed text used by generic `Persistence::Save` / `Persistence::Load` workflows.

For legacy visualizer exports such as sampled functions, curves, fields, ODE
solutions, and particle simulations, use `.mml` presentation files documented in
[SerializerFormats.md](SerializerFormats.md). Those files are stable visualizer
inputs, but they are not general object round-trip persistence files.

---

## Format Overview

| Format | Extension | Purpose | Human readable | Current object support |
|--------|-----------|---------|----------------|------------------------|
| Visualizer text | `.mml` | Presentation export for plotting and visualizers | Yes | Export-only sampled data |
| MML JSON object | `.mmlj` | Structured object persistence | Yes | `Vector`, `VectorN`, `Matrix`, `MatrixNM` |
| MML binary object | `.mmlb` | Compact object persistence | No | real/complex dynamic vectors and matrices |
| Object text | `.txt`, `.dat` | Simple numeric object persistence | Yes | dynamic vectors and matrices |
| CSV helpers | `.csv` | Matrix I/O and inspection | Yes | matrices |

Use `.mmlj` when you want readable object files, schema metadata, golden-file
fixtures, or easy debugging. Use `.mmlb` when you want compact, exact binary
payloads for real or complex vectors and dense matrices.

---

## Headers

Use the persistence umbrella header for the public surface:

```cpp
#include <mml/tools/Persistence.h>
```

The concrete implementation headers are:

```cpp
#include <mml/tools/persistence/PersistenceBase.h>
#include <mml/tools/persistence/JSON.h>
#include <mml/tools/persistence/BinaryBase.h>
#include <mml/tools/persistence/VectorBinary.h>
#include <mml/tools/persistence/MatrixBinary.h>
#include <mml/tools/persistence/VectorJSON.h>
#include <mml/tools/persistence/VectorIO.h>
#include <mml/tools/persistence/MatrixJSON.h>
```

---

## Basic Examples

### Vector Text Persistence

`Vector<T>` no longer owns `SaveToFile` or `LoadFromFile`. Those APIs are removed with
no compatibility aliases. Include `Persistence.h` (or `persistence/VectorIO.h`) and use
`Persistence::Save` / `Load`; generic vector dispatch is no longer owned by `VectorJSON.h`.

```cpp
Vector<Real> values{1.25, -2.5, std::nextafter(Real(1), Real(2))};
const auto filename = std::filesystem::temp_directory_path() / "mml_vector_demo.txt";
IOResult saved = Persistence::Save(values, filename.string());
Vector<Real> restored;
IOResult loaded = Persistence::Load(filename.string(), restored);
```

Always check `IOResult`. Default file format inference accepts `.txt`, `.dat`, or `.mml`
as object text, `.mmlj` as JSON and `.mmlb`/`.bin` as binary. Unknown extensions require an
explicit format; vector CSV is not implemented. A count-prefixed vector `.mml` file is
**not** a sampled-function or other visualizer presentation file.

Text retains the existing layout: a nonnegative element count followed by one value per line:

```text
3
1
-2
3
```

The reader accepts whitespace-separated values, including existing count-prefixed files.
An empty vector is represented by `0`. Supported text scalars are integers (excluding `bool`),
real floating-point types and complex floating-point types. Character-sized integers are
written as decimal numbers, not character glyphs. Complex values use `(real,imag)` syntax,
with optional internal whitespace on input.

Automatic precision uses the actual scalar or complex component's `max_digits10`, independent
of configured `Real`. Finite values round-trip exactly; signed zero is preserved. Special
tokens are `nan`, `inf`, and `-inf`, including within complex components. NaN payload bits
and NaN sign are not preserved. Formatting is classic-locale and caller stream formatting
is restored on success, returned failure, or exceptions.
Long-double text is parsed directly in its native type with the classic-locale reader,
including complex components. This does not narrow through `double` or require a
`std::from_chars` overload for `long double`, which some standard libraries do not provide.
Representable subnormals remain valid even when the stream implementation reports a range
warning; overflow, nonzero underflow to zero and trailing nonnumeric input are still rejected.

```cpp
std::stringstream text;
text << std::fixed << std::setprecision(2);
IOResult streamed = Persistence::Save(text, values, Persistence::Format::Text);
IOResult readBack = Persistence::Load(text, restored, Persistence::Format::Text);
```

Stream operations require an explicit format. File overloads also accept options in the
same order as matrix persistence: `Save(vector, filename, saveOptions, format)` and
`Load(filename, vector, loadOptions, format)`. Unsupported scalar/format combinations return
`UNSUPPORTED_SCALAR` or `INVALID_FORMAT`; integer or complex text requests do not instantiate
unsupported JSON/binary codecs.

Generic vector loads are **transactional for text, JSON and binary**: the destination changes
only after a complete successful decode. Direct format-specific codec APIs retain their existing
contracts. Counts are validated before resizing, and the existing `max_allocation_bytes` budget
limits the decoded vector payload (not total parser/process memory). Malformed or truncated
text reports the input line; file results retain the filename. `strict_schema = true` rejects
trailing text data, while `false` permits following data after the declared values.

```cpp
Persistence::LoadOptions limited;
limited.max_allocation_bytes = sizeof(Real);
Vector<Real> unchanged{9, 8};
std::istringstream oversized("2\n1\n2\n");
IOResult rejected = Persistence::Load(
    oversized, unchanged, Persistence::Format::Text, limited);
// ALLOCATION_LIMIT_EXCEEDED; unchanged is still {9, 8}.
```

Stream exception masks retain standard ostream/istream behavior; enabled I/O exceptions
propagate while formatting and the load destination remain unchanged. Load allocation/capacity
failures return explicit allocation errors. Text does not embed object metadata.

Runnable counterpart: `Docs_Demo_VectorPersistence()` in
[docs_demo_serializer.cpp](../../src/docs_demos/tools/docs_demo_serializer.cpp).
Run `MML_DocsApp --vector-persistence`; this demonstrates file/stream round trips, integer
and complex text, special values, failure atomicity and allocation limits.

### Vector JSON Round Trip

```cpp
#include <mml/tools/Persistence.h>

using namespace MML;

Vector<Real> v{1.25, -2.5, 3.75};

IOResult saved = Persistence::Save(v, "vector.mmlj");
if (!saved.success) {
    std::cerr << saved.message << '\n';
}

Vector<Real> loaded;
IOResult loadedResult = Persistence::Load("vector.mmlj", loaded);
```

The same operation can be performed explicitly:

```cpp
Persistence::SaveJson(v, "vector.mmlj");
Persistence::LoadJson("vector.mmlj", loaded);
```

### Vector Binary Round Trip

```cpp
Vector<double> v{1.0, 2.0, 3.0};

Persistence::Save(v, "vector.mmlb");

Vector<double> loaded;
Persistence::Load("vector.mmlb", loaded);
```

Binary dynamic vector files use the envelope magic `MML_VECT`.

Vectors and matrices support `float`, `double`, `long double`,
`std::complex<float>`, and `std::complex<double>`. Complex values encode each
real/imaginary component in little-endian order. The scalar metadata identifies
the exact stored type.

### Matrix JSON Round Trip

```cpp
Matrix<Real> A(2, 3);
A(0, 0) = 1.0;
A(0, 1) = 2.0;
A(0, 2) = 3.0;
A(1, 0) = 4.0;
A(1, 1) = 5.0;
A(1, 2) = 6.0;

Persistence::Save(A, "matrix.mmlj");

Matrix<Real> B;
Persistence::Load("matrix.mmlj", B);
```

Matrix JSON records `layout: row_major` and stores the matrix data as a flat
row-major array.

### Matrix Binary Round Trip

```cpp
Matrix<double> A(2, 2);
A(0, 0) = 1.0;
A(0, 1) = 2.0;
A(1, 0) = 3.0;
A(1, 1) = 4.0;

Persistence::Save(A, "matrix.mmlb");

Matrix<double> B;
Persistence::Load("matrix.mmlb", B);
```

Binary dynamic matrix files use the envelope magic `MML_MATX`.

### Fixed-Size JSON Types

`VectorN` and `MatrixNM` currently support JSON persistence:

```cpp
VectorN<Real, 3> direction{1.0, 0.0, 0.0};
Persistence::SaveJson(direction, "direction.mmlj");

VectorN<Real, 3> loadedDirection;
Persistence::LoadJson("direction.mmlj", loadedDirection);

MatrixNM<Real, 2, 3> T{1.0, 2.0, 3.0,
                       4.0, 5.0, 6.0};
Persistence::SaveJson(T, "transform.mmlj");
```

A fixed-size load rejects files whose `shape` does not match the compile-time
size.

### Presentation Export Example

A sampled ODE solution or function export is still a `.mml` presentation file:

```cpp
std::vector<std::string> legend = {"x", "v"};
Persistence::SaveODESolutionAsMultiFunc(solution, "Oscillator", legend,
                                       "oscillator.mml");
```

That file is intended for visualizer workflows. It is not the same contract as
`Persistence::Save(solution, "solution.mmlj")`, which is not implemented yet for
ODE solutions.

### Planned Sampled Function Persistence

Executable function bodies cannot be persisted. MML can persist sampled function
data: nodes, values, labels, domain metadata, scalar metadata, and optional source
annotations. Loading that data should reconstruct an interpolated function chosen
explicitly by the caller.

The intended API shape is:

```cpp
RealFunction f([](Real x) { return std::sin(x); });

Persistence::SaveSampledFunction(
    f,
    "sin.mmlj",
    Persistence::SampleGrid{0.0, Constants::PI, 64},
    Persistence::SaveOptions{}
);

auto linear = Persistence::LoadLinearFunction("sin.mmlj");
if (linear.result.success) {
  Real y = linear.function(Constants::PI / 4.0);
}

auto spline = Persistence::LoadSplineFunction("sin.mmlj");

auto polynomial = Persistence::LoadPolynomialFunction(
  "sin.mmlj",
  Persistence::PolynomialInterpolationOptions{.order = 5}
);
```

The important contract is that the load APIs do not recover executable code.
They load persisted sample data into a concrete interpolation model selected by
the user. The first implementation supports:

| Selection | Reconstructed type | Extra options |
|-----------|--------------------|---------------|
| `Linear` | `LinearInterpRealFunc` | optional extrapolation policy |
| `Polynomial` | `PolynomInterpRealFunc` | interpolation order / point count |
| `Spline` | `SplineInterpRealFunc` | optional endpoint derivatives |

The schema should store enough information to recreate the data independently of
the interpolation chosen at load time:

```json
{
  "mml": {
    "format": "MML_JSON",
    "version": 1,
    "object": "SampledRealFunction",
    "object_version": 1,
    "scalar": "Real",
    "scalar_bytes": 8,
    "scalar_encoding": "ieee754",
    "real_type": "double"
  },
  "domain": [0.0, 3.141592653589793],
  "nodes": [0.0, 0.5, 1.0],
  "values": [0.0, 0.4794255386, 0.8414709848],
  "metadata": {
    "label": "sin(x)",
    "source": "sampled from IRealFunction"
  }
}
```

Readers must validate matching node/value lengths, strictly valid node data for
the requested interpolator, scalar metadata, schema version, and interpolation
options before constructing the target interpolation object.

Implemented load helpers return `LoadFunctionResult<T>`, which contains both a
`IOResult` and the reconstructed interpolation object. Check
`result.success` before using `function`:

```cpp
auto loaded = Persistence::LoadSplineFunction("sin.mmlj");
if (loaded.result.success) {
  Real y = loaded.function(0.25);
}
```

Current sampled-function validation uses the same `IOError` vocabulary as
other persistence APIs:

| Condition | Error |
|-----------|-------|
| invalid sampling range or point count | `INVALID_PARAMETERS` |
| duplicate or non-monotonic nodes | `INVALID_PARAMETERS` |
| mismatched node/value lengths | `SCHEMA_MISMATCH` on load, `INVALID_PARAMETERS` on explicit save |
| wrong scalar metadata | `UNSUPPORTED_SCALAR` |
| unsupported schema version | `UNSUPPORTED_VERSION` |
| bad polynomial order | `INVALID_PARAMETERS` |

Existing `.mml` function visualizer exports remain unchanged and export-only.
Use `.mmlj` sampled-function persistence when you need to load the samples back
into an interpolation object.

---

## Options

### SaveOptions

```cpp
Persistence::SaveOptions options;
options.precision = 0;
options.pretty_json = true;
options.include_metadata = true;
options.allow_lossy = false;
options.metadata.title = "test fixture";
options.metadata.tags["source"] = "unit-test";
```

`precision = 0` (the default) selects automatic round-trip precision. Vector text and matrix
text/CSV use `std::numeric_limits<T>::max_digits10`, or the component type for
complex values, regardless of the configured `Real`. JSON uses the round-trip
precision of its internal `double` numeric representation. A positive precision
explicitly requests that many significant digits and can intentionally lose
information; a negative precision is an error. Binary payloads do not use this
text option.

`pretty_json` controls indentation and
newlines. User metadata is available for object-persistence formats, but the
current dense vector/matrix serializers only emit required schema metadata.

### File Save Validation and Completion

Persistence file saves validate their requests before opening the destination.
Empty or embedded-NUL filenames, unsupported format/scalar combinations, negative
text/CSV/JSON precision, and invalid JSON numeric data are rejected without
creating a file or truncating an existing one. JSON values must be finite and
within its internal `double` range before conversion. Text and binary formats
retain their existing special-value support; binary continues to ignore text
precision and uses the existing envelope payload limit.

Sampled-function saves also check sample counts, matching node/value lengths,
finite numeric data and strictly monotonic nodes before opening. Sampling from
`IRealFunction` evaluates the function once at each generated node, before the
file is opened, so an invalid result or a propagated callback exception cannot
truncate an existing destination. Invalid grids (including nonfinite endpoints),
options and filenames are rejected before callbacks run. Interpolated functions
use the same validated data-save path.

Successful file-save results are returned only after checked flush and close,
including all sampled/interpolated-function routes. `IOResult` preserves the
filename and original validation error; write/finalization failures report
`WRITE_FAILED` with an available byte offset.

This is **not atomic replacement**: once a valid request opens the destination,
a later I/O failure can leave a truncated or partially written file. Stream
overloads do not flush or close caller-owned streams.

Runnable counterpart: `Docs_Demo_SavePrevalidation()` in
`src/docs_demos/tools/docs_demo_serializer.cpp`, included in
`MML_DocsApp --persistence-portability`. It checks that a rejected nonfinite JSON
save leaves an existing sentinel file unchanged.

### Exact Matrix Text/CSV Round Trips

Default file helpers and stream overloads share the same round-trip formatting.
They use the classic locale and default floating-point notation, independent of
the caller's locale, `fixed`/`scientific`/`hexfloat`, precision, or padding.
Stream saves and loads restore the caller's locale, flags, precision, width,
and fill character, including on errors and exceptions. Complex CSV cells are
quoted so the component separator is not mistaken for a column separator.

`nan`, `inf` and `-inf` can be loaded again. Every cell must be a complete number, so
`1.5abc` is an error, and a failed load leaves the target matrix unchanged. Blank lines and
a UTF-8 byte order mark are skipped. The number of rows is limited only by `LoadOptions`.

```cpp
auto require = [](const IOResult& result) {
    if (!result.success)
        throw std::runtime_error(result.message);
};
Persistence::SaveOptions options; // precision == 0: automatic
Matrix<double> original(1, 2);
original(0, 0) = std::nextafter(1.0, 2.0);
original(0, 1) = 1.0 / 7.0;
std::stringstream text;
text << std::fixed << std::setprecision(2);
require(Persistence::Save(text, original, Persistence::Format::Text, options));
Matrix<double> restored;
require(Persistence::Load(text, restored, Persistence::Format::Text));
if (restored(0, 0) != original(0, 0) || restored(0, 1) != original(0, 1))
    throw std::runtime_error("Matrix text round trip lost precision");
```

Runnable counterpart: `Docs_Demo_PersistencePortability()` in
`src/docs_demos/tools/docs_demo_serializer.cpp`. Run
`MML_DocsApp --persistence-portability` to verify exact text round trips,
caller-format restoration, and canonical binary long-double storage.

### LoadOptions

```cpp
Persistence::LoadOptions options;
options.strict_schema = true;
options.allow_scalar_conversion = false;
options.max_allocation_bytes = 1ull << 30;

Matrix<Real> A;
Persistence::LoadJson("matrix.mmlj", A, options);
```

`max_allocation_bytes` is enforced before allocating vector or matrix storage.
This protects readers from unreasonable or corrupted file dimensions.

---

## JSON Schema

All MML JSON object-persistence files use a top-level object with an `mml`
header plus object-specific fields.

### Vector

```json
{
  "mml": {
    "format": "MML_JSON",
    "version": 1,
    "object": "Vector",
    "object_version": 1,
    "scalar": "Real",
    "scalar_bytes": 8,
    "scalar_encoding": "ieee754",
    "real_type": "double"
  },
  "shape": [3],
  "data": [1.25, -2.5, 3.75]
}
```

### VectorN

`VectorN<T,N>` uses the same payload shape as `Vector`, but the object kind is
`VectorN`. The loader checks that `shape[0] == N`.

```json
{
  "mml": {
    "format": "MML_JSON",
    "version": 1,
    "object": "VectorN",
    "object_version": 1,
    "scalar": "Real",
    "scalar_bytes": 8,
    "scalar_encoding": "ieee754",
    "real_type": "double"
  },
  "shape": [3],
  "data": [1, 0, 0]
}
```

### Matrix

```json
{
  "mml": {
    "format": "MML_JSON",
    "version": 1,
    "object": "Matrix",
    "object_version": 1,
    "scalar": "Real",
    "scalar_bytes": 8,
    "scalar_encoding": "ieee754",
    "layout": "row_major",
    "real_type": "double"
  },
  "shape": [2, 3],
  "data": [1, 2, 3, 4, 5, 6]
}
```

### MatrixNM

`MatrixNM<T,N,M>` uses the same schema as `Matrix`, but the object kind is
`MatrixNM`. The loader checks that `shape == [N, M]`.

### Required JSON Fields

| Field | Meaning |
|-------|---------|
| `mml.format` | Must be `MML_JSON` |
| `mml.version` | JSON container version, currently `1` |
| `mml.object` | `Vector`, `VectorN`, `Matrix`, or `MatrixNM` |
| `mml.object_version` | Object schema version, currently `1` |
| `mml.scalar` | Logical scalar name, such as `Real`, `float`, or `double` |
| `mml.scalar_bytes` | Stored scalar size in bytes |
| `mml.scalar_encoding` | Currently `ieee754` |
| `mml.real_type` | Concrete `Real` backing type when `scalar == Real` |
| `mml.layout` | Required for matrix types, currently `row_major` |
| `shape` | `[count]` for vectors, `[rows, cols]` for matrices |
| `data` | Flat numeric array matching `shape` |

The current JSON serializers support floating-point scalar types. Exact numeric
types such as rational and big integer are intentionally not part of this first
dense implementation.

### Checked JSON Numeric Conversions

Container/schema versions and scalar byte sizes must be integral and match their
supported values; they are never truncated to integers. Shape dimensions must be
finite nonnegative integers within `int` range, checked before conversion or
allocation. This includes the preserved decimal token: a fraction that rounds to
an integer in the parser's `double` cache is still rejected. Integral decimal or
exponential spellings such as `1.0` and `10e-1` remain valid.

When `mml.scalar` is `Real`, the emitted `mml.real_type` is required and must match
the target backing type, including when two types happen to have the same byte
size. Missing, non-string or mismatched values return `UNSUPPORTED_SCALAR`.
Neither `strict_schema = false` nor `allow_scalar_conversion = true` bypasses
these checks or enables a new cross-scalar JSON conversion mode. Existing
conversion support in other formats is unchanged.

Every dense payload value, and sampled-function domain/node/value, is checked
against the finite target scalar range before any narrowing or destination
mutation. Overflow returns `UNSUPPORTED_SCALAR`; invalid dimensions return
`SCHEMA_MISMATCH`, or `ALLOCATION_LIMIT_EXCEEDED` for integral dimensions beyond
the supported range. Unsupported version fields retain `UNSUPPORTED_VERSION`.
Diagnostics are returned through `IOResult`, and rejected loads leave their
destination unchanged.

JSON retains its internal `double` numeric representation. Ordinary in-range
rounding, explicitly requested low-precision output, and underflow to zero remain
allowed; these checks do not require exact payload representability or add a new
precision-loss policy.

Runnable counterpart: `Docs_Demo_JsonConversions()` in
`src/docs_demos/tools/docs_demo_serializer.cpp`, called by
`MML_DocsApp --persistence-portability`:

```cpp
Vector<float> original{1, 2};
std::ostringstream saved;
if (!Persistence::SaveJson(saved, original).success)
    throw std::runtime_error("Could not encode JSON conversion example");
auto parsed = Persistence::ParseJson(saved.str());
if (!parsed.result.success)
    throw std::runtime_error(parsed.result.message);
parsed.value.object_value.at("shape").array_value[0] = Persistence::JsonValue::Number(2.9);
std::stringstream malformed;
if (!Persistence::WriteJson(malformed, parsed.value).success)
    throw std::runtime_error("Could not encode malformed-dimension example");
Vector<float> destination{9};
const auto rejected = Persistence::LoadJson(malformed, destination);
if (rejected.error != IOError::SCHEMA_MISMATCH || destination != Vector<float>{9})
    throw std::runtime_error("Fractional JSON dimension was not rejected transactionally");
```

---

## Binary Layout

All generic `.mmlb` files use a 48-byte envelope header followed by an
object-specific payload. Integer header and payload shape fields are encoded as
little-endian values. Floating-point payload values are stored as their IEEE 754
bit representation in little-endian byte order.

### Envelope Header

| Offset | Size | Field |
|--------|------|-------|
| 0 | 8 | magic, `MML_` plus object code, such as `MML_VECT` or `MML_MATX` |
| 8 | 2 | container version, currently `1` |
| 10 | 2 | header size, currently `48` |
| 12 | 4 | object kind enum |
| 16 | 4 | object schema version, currently `1` for dense vectors/matrices |
| 20 | 4 | scalar type enum |
| 24 | 4 | scalar byte size |
| 28 | 4 | endian marker `0x01020304` |
| 32 | 8 | payload byte count |
| 40 | 4 | flags, currently `0` |
| 44 | 4 | sidecar metadata policy enum |

Envelope v1 requires `header_size == 48`. Smaller declarations and larger
declarations, even with physically present extension bytes, are rejected with
`SCHEMA_MISMATCH`; this implementation does not interpret or skip extensions.
An incomplete base header returns `TRUNCATED_INPUT`.

Concrete `Vector<T>`, `Matrix<T>`, and `std::vector<std::complex<T>>` binary
readers support **object schema version 1 only**. Other positive versions return
`UNSUPPORTED_VERSION`; zero is malformed and returns `SCHEMA_MISMATCH`.
These header/schema failures happen before reading the shape or resizing the
destination, including through file and format-dispatch overloads. Neither
`strict_schema=false` nor `allow_scalar_conversion=true` enables an unknown schema.
The low-level envelope helpers still accept positive future object versions,
such as 2, for header inspection or future codec implementations; that does not
mean the current dense payload readers can decode them.

The current sidecar enum is retained as metadata: dense readers do not locate or
require a sidecar file, even for `Required`. A successful stream read consumes
exactly one declared dense payload and leaves trailing bytes for the caller;
file readers do not reject trailing bytes either. This change adds no sidecar,
trailing-byte, or checksum enforcement. Do not treat successful decoding as a
cryptographic integrity guarantee.

Runnable counterpart: `Docs_Demo_BinarySchema()` in
[docs_demo_serializer.cpp](../../src/docs_demos/tools/docs_demo_serializer.cpp),
selected by `MML_DocsApp --binary-schema`.

### Object Codes

| Magic | Object |
|-------|--------|
| `MML_VECT` | dynamic real or complex `Vector<T>` |
| `MML_MATX` | dynamic real or complex `Matrix<T>` |

The envelope helpers also reserve codes for future `VectorN`, `MatrixNM`, sparse
matrices, tensors, ODE solutions, and sampled data. Those object payloads are
not implemented yet.

### Scalar Type Enum

| Enum | Meaning | Byte size |
|------|---------|-----------|
| `Float32` | `float` | 4 |
| `Float64` | `double` / current `Real` | 8 |
| `LongDouble` | `long double` canonical binary value | 24 |
| `ComplexFloat32` | `std::complex<float>` | 8 |
| `ComplexFloat64` | `std::complex<double>` | 16 |

The `LongDouble` payload does not copy ABI bytes. It stores value class, sign,
source precision, binary exponent, and a 128-bit significand in a fixed 24-byte
record. This avoids platform-specific padding and x87 representation details.
The 24-byte width is a wire-format constant, not `sizeof(long double)`. It is
recorded in the envelope and checked before decoding. `float` and `double`
require IEEE-754 binary32/binary64 host representations and use explicit
little-endian 4/8-byte words; complex scalars encode two such words.
A reader rejects a finite value whose source precision exceeds the target
platform's `long double` precision or whose exponent/subnormal value cannot be
represented exactly. Invalid class/sign/precision fields, non-normalized
significands, and nonzero zero/nonfinite payload fields are rejected. Signed
zero, infinity, and NaN classification are preserved; NaN payload bits are not.

### Vector Payload

After the 48-byte envelope:

| Offset from payload start | Size | Field |
|---------------------------|------|-------|
| 0 | 8 | element count, `uint64` |
| 8 | `count * scalar_bytes` | scalar payload |

### Matrix Payload

After the 48-byte envelope:

| Offset from payload start | Size | Field |
|---------------------------|------|-------|
| 0 | 8 | row count, `uint64` |
| 8 | 8 | column count, `uint64` |
| 16 | `rows * cols * scalar_bytes` | row-major scalar payload |

---

## Validation And Troubleshooting

All new object-persistence APIs return `IOResult` and do not throw for
normal validation failures.

```cpp
auto result = Persistence::Load("matrix.mmlj", A);
if (!result.success) {
    std::cerr << SerializeErrorName(result.error) << ": "
              << result.message << '\n';
}
```

| Error | Common cause | Typical remedy |
|-------|--------------|----------------|
| `FILE_NOT_OPENED` | Path is wrong or output directory does not exist | Check path and permissions |
| `INVALID_FORMAT` | Wrong extension or invalid envelope magic | Use the correct file format |
| `UNSUPPORTED_VERSION` | Future container or object schema version | Upgrade MML or migrate the file explicitly |
| `TYPE_MISMATCH` | Loading `Matrix` data into `Vector`, or magic object code disagrees with header kind | Check target type and file identity |
| `ENDIAN_MISMATCH` | Binary endian marker is not `0x01020304` | Regenerate the file or add a future byte-swap path |
| `ALLOCATION_LIMIT_EXCEEDED` | Shape or payload size exceeds `LoadOptions::max_allocation_bytes`, overflows byte count, or exceeds supported dimensions | Raise the limit only for trusted files or fix corrupted metadata |
| `SCHEMA_MISMATCH` | Missing `mml` header, wrong `shape`, wrong `layout`, data length mismatch, nonzero binary flags | Inspect schema metadata and regenerate the file |
| `MALFORMED_INPUT` | Invalid JSON syntax or non-numeric dense data | Fix file syntax or data array values |
| `UNSUPPORTED_SCALAR` | Scalar metadata does not match target type or uses unsupported scalar encoding | Load into matching type or regenerate with supported scalar |
| `TRUNCATED_INPUT` | Binary file ends before the declared header, shape, or payload data | Recopy or regenerate the file |

### Allocation Limits

For untrusted files, set a smaller limit:

```cpp
Persistence::LoadOptions options;
options.max_allocation_bytes = 64 * 1024 * 1024;

Matrix<Real> A;
auto result = Persistence::LoadJson("matrix.mmlj", A, options);
```

The dense JSON and binary loaders validate shape and byte counts before resizing
`Vector` or `Matrix` storage.

### Scalar Mismatch

Scalar metadata is strict. A file with `scalar: "float"` is rejected when loading
into `Vector<Real>` or `Matrix<Real>`. Scalar conversion is intentionally not
performed in the first implementation.

### Version Policy

The current JSON container version is `1`. The current binary envelope version is
`1`, with an exact 48-byte header. Concrete dense binary readers require object
schema version `1`; positive future versions return `UNSUPPORTED_VERSION`.
Low-level envelope helpers validate header structure, not concrete payload schemas.

---

## Testing Commands

Focused serializer tests:

```powershell
& .\build\tests\Release\MML_Tests.exe '[Serializer][VectorJSON],[Serializer][MatrixJSON],[Serializer][DenseBinary],[Serializer][DenseGuards]'
```

Single-header smoke test after regenerating `MML.h`:

```powershell
python tools\create_MML_single_header\create_header.py
cmake --build build --config Release --target MML_SingleHeader_Tests --parallel
& .\build\tests\Release\MML_SingleHeader_Tests.exe
```

Full suite:

```powershell
& .\build\tests\Release\MML_Tests.exe
```
