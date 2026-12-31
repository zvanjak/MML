///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        MatrixIO.h                                                          ///
///  Description: Matrix text/CSV I/O and persistence format dispatch                ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

#if !defined MML_MATRIX_IO_H
#define MML_MATRIX_IO_H

#include <mml/MMLBase.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/tools/CsvUtils.h>
#include <mml/tools/persistence/MatrixBinary.h>
#include <mml/tools/persistence/MatrixJSON.h>
#include <mml/tools/persistence/VectorIO.h>
#include <mml/tools/TextIOFormat.h>

#include <fstream>
#include <locale>
#include <sstream>
#include <vector>
#include <string>
#include <string_view>

namespace MML
{
namespace Persistence
{
	template<class Type>
	IOResult Save(std::ostream& out, const Matrix<Type>& mat, Format format, const SaveOptions& options);
	template<class Type>
	IOResult Load(std::istream& in, Matrix<Type>& outMat, Format format, const LoadOptions& options);

	namespace Detail
	{
		/// Parse one whole matrix element. Unlike stream extraction this accepts nan and inf, which are
		/// written for such elements, and rejects text after a number.
		template<class Type>
		bool ParseMatrixElement(std::string_view text, Type& value) {
			const auto trim = [](std::string_view part) {
				const auto first = part.find_first_not_of(" \t\r\n\v\f");
				return first == std::string_view::npos ? std::string_view{}
					: part.substr(first, part.find_last_not_of(" \t\r\n\v\f") - first + 1);
			};
			text = trim(text);
			if constexpr (is_std_complex<Type>::value && VectorTextScalarSupported<Type>()) {
				typename Type::value_type real{}, imaginary{};
				if (text.size() >= 2 && text.front() == '(' && text.back() == ')') {
					text = text.substr(1, text.size() - 2);
					const auto comma = text.find(',');
					if (comma != std::string_view::npos && !ParseVectorNumber(trim(text.substr(comma + 1)), imaginary))
						return false;
					text = trim(text.substr(0, comma));
				}
				if (!ParseVectorNumber(text, real))
					return false;
				value = Type(real, imaginary);
				return true;
			} else if constexpr (VectorTextScalarSupported<Type>()) {
				return ParseVectorNumber(text, value);
			} else {
				std::istringstream stream{std::string(text)};
				stream.imbue(std::locale::classic());
				return (stream >> value) && (stream >> std::ws).eof();
			}
		}

		/// Read the next element up to whitespace; a complex value (real, imaginary) can contain spaces.
		inline bool ReadMatrixToken(std::istream& in, std::string& token) {
			if (!(in >> token))
				return false;
			while (token.front() == '(' && token.back() != ')') {
				std::string rest;
				if (!(in >> rest))
					return false;
				token += rest;
			}
			return true;
		}

		template<class Type>
		Matrix<Type> MatrixFromElements(int rows, int cols, const std::vector<Type>& elements) {
			Matrix<Type> matrix(rows, cols);
			std::size_t index = 0;
			for (int i = 0; i < rows; ++i)
				for (int j = 0; j < cols; ++j)
					matrix(i, j) = elements[index++];
			return matrix;
		}

		/// The matrix is changed only by a successful load. Memory grows with the elements that are really
		/// there, so wrong dimensions in the file cannot cause a huge allocation.
		template<class Type>
		IOResult ReadMatrixText(std::istream& in, Matrix<Type>& outMat,
		                        std::size_t maxBytes = std::numeric_limits<std::size_t>::max()) {
			TextIO::ScopedTextFormat guard(in);
			int rows = 0, cols = 0;
			in >> rows >> cols;
			if (in.fail() || rows <= 0 || cols <= 0)
				return SerializeFailure(IOError::INVALID_FORMAT, "Invalid matrix dimensions");
			const auto count = static_cast<std::uint64_t>(rows) * static_cast<std::uint64_t>(cols);
			if (count > maxBytes / sizeof(Type))
				return SerializeFailure(IOError::ALLOCATION_LIMIT_EXCEEDED, "Matrix text data exceeds configured allocation limit");
			std::vector<Type> elements;
			std::string token;
			for (std::uint64_t index = 0; index < count; ++index) {
				Type value{};
				if (!ReadMatrixToken(in, token))
					return SerializeFailure(IOError::READ_FAILED, "Stream error while reading matrix data");
				if (!ParseMatrixElement(token, value))
					return SerializeFailure(IOError::READ_FAILED, "Invalid or out-of-range matrix element: " + token);
				elements.push_back(value);
			}
			outMat = MatrixFromElements(rows, cols, elements);
			return IOResult::Success();
		}

		template<class Type>
		IOResult ReadMatrixCSV(std::istream& in, Matrix<Type>& outMat,
		                       std::size_t maxBytes = std::numeric_limits<std::size_t>::max()) {
			std::vector<std::vector<std::string>> records;
			std::vector<std::int64_t> lines;
			const auto read = CsvUtils::ReadRecords(in, records, lines);
			if (!read)
				return read;
			if (records.empty())
				return SerializeFailure(IOError::READ_FAILED, "No matrix data found").At(1, IOOffsetKind::Line);
			const std::size_t cols = records.front().size();
			if (records.size() > maxBytes / sizeof(Type) / cols)
				return SerializeFailure(IOError::ALLOCATION_LIMIT_EXCEEDED, "Matrix CSV data exceeds configured allocation limit");
			std::vector<Type> elements;
			for (std::size_t row = 0; row < records.size(); ++row) {
				if (records[row].size() != cols)
					return SerializeFailure(IOError::SCHEMA_MISMATCH, "Inconsistent CSV matrix row width")
						.At(lines[row], IOOffsetKind::Line);
				for (const std::string& cell : records[row]) {
					Type value{};
					if (!ParseMatrixElement(cell, value))
						return SerializeFailure(IOError::INVALID_FORMAT, "Unparsable CSV cell: '" + cell + "'")
							.At(lines[row], IOOffsetKind::Line);
					elements.push_back(value);
				}
			}
			outMat = MatrixFromElements(static_cast<int>(records.size()), static_cast<int>(cols), elements);
			return IOResult::Success();
		}

		template<class Type>
		void WriteMatrixElement(std::ostream& out, const Type& value) {
			if constexpr (VectorTextScalarSupported<Type>())
				WriteVectorTextValue(out, value);
			else
				out << value;
		}
	}

	///////////////////////////////////////////////////////////////////////////////////////////
	///                               Text File I/O                                         ///
	///////////////////////////////////////////////////////////////////////////////////////////

	/**
	 * @brief Load matrix from text file (space-separated values)
	 * @tparam Type Matrix element type
	 * @param filename Path to input file
	 * @param outMat Matrix to populate
	 * @return IOResult with success/failure info
	 * 
	 * File format:
	 * - First line: rows cols
	 * - Following lines: space-separated matrix elements (row by row)
	 */
	template<class Type>
	IOResult LoadMatrixFromFile(const std::string& filename, Matrix<Type>& outMat) {
		std::ifstream file(filename);
		TextIO::ApplyClassicFormat(file);
		if (!file.is_open()) {
			return IOResult{false, IOError::FILE_NOT_OPENED, "Could not open file " + filename + " for reading", filename}.WithFile(filename);
		}

		return InputResult(file, Detail::ReadMatrixText(file, outMat), filename);
	}

	/**
	 * @brief Save matrix to text file
	 * @tparam Type Matrix element type
	 * @param mat Matrix to save
	 * @param filename Path to output file
	 * @return IOResult with success/failure info
	 */
	template<class Type>
	IOResult SaveMatrixToFile(const Matrix<Type>& mat, const std::string& filename) {
		const auto validation = Detail::ValidateSaveFilename(filename);
		if (!validation.success) return validation;
		std::ofstream file(filename);
		TextIO::ApplyClassicFormat(file);
		if (!file.is_open()) {
			return IOResult{false, IOError::FILE_NOT_OPENED, "Could not create file " + filename + " for writing", filename}.WithFile(filename);
		}
		
		return FinishOutputFile(file, filename, Save(file, mat, Format::Text, SaveOptions{}));
	}

	///////////////////////////////////////////////////////////////////////////////////////////
	///                               CSV File I/O                                          ///
	///////////////////////////////////////////////////////////////////////////////////////////

	/**
	 * @brief Load matrix from CSV file
	 * @tparam Type Matrix element type
	 * @param filename Path to CSV file
	 * @param outMat Matrix to populate
	 * @return IOResult with success/failure info
	 */
	template<class Type>
	IOResult LoadMatrixFromCSV(const std::string& filename, Matrix<Type>& outMat) {
		std::ifstream file(filename);
		TextIO::ApplyClassicFormat(file);
		if (!file.is_open())
			return IOResult{false, IOError::FILE_NOT_OPENED, "Could not open CSV file " + filename, filename}.WithFile(filename);

		return InputResult(file, Detail::ReadMatrixCSV(file, outMat), filename);
	}

	/**
	 * @brief Save matrix to CSV file
	 * @tparam Type Matrix element type
	 * @param mat Matrix to save
	 * @param filename Path to CSV file
	 * @return IOResult with success/failure info
	 */
	template<class Type>
	IOResult SaveMatrixToCSV(const Matrix<Type>& mat, const std::string& filename) {
		const auto validation = Detail::ValidateSaveFilename(filename);
		if (!validation.success) return validation;
		std::ofstream file(filename);
		TextIO::ApplyClassicFormat(file);
		if (!file.is_open())
			return IOResult{false, IOError::FILE_NOT_OPENED, "Could not create CSV file " + filename, filename}.WithFile(filename);

		return FinishOutputFile(file, filename, Save(file, mat, Format::CSV, SaveOptions{}));
	}

	template<class Type>
	IOResult Save(std::ostream& out, const Matrix<Type>& mat, Format format) {
		return Save(out, mat, format, SaveOptions{});
	}

	template<class Type>
	IOResult Save(std::ostream& out, const Matrix<Type>& mat, Format format, const SaveOptions& options) {
		if (format == Format::Binary) {
			if constexpr (Detail::BinaryScalarTypeFor<Type>() != BinaryScalarType::Unknown)
				return SaveBinary(out, mat, options);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Unsupported Matrix binary scalar");
		}
		if (format == Format::JSON) {
			if constexpr (std::is_floating_point_v<Type>)
				return SaveJson(out, mat, options);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Matrix JSON requires real floating-point scalars");
		}
		if (format != Format::Text && format != Format::CSV)
			return SerializeFailure(IOError::INVALID_FORMAT, "Stream serialization requires an explicit format");
		if (options.precision < 0)
			return SerializeFailure(IOError::INVALID_PARAMETERS, "Text precision must be zero (automatic) or positive");
		const int precision = options.precision == 0 ? TextIO::RoundTripPrecision<Type>() : options.precision;
		TextIO::ScopedTextFormat guard(out, precision);
		switch (format)
		{
		case Format::Text:
			out << mat.rows() << " " << mat.cols() << std::endl;
			for (int i = 0; i < mat.rows(); ++i) {
				for (int j = 0; j < mat.cols(); ++j) {
					Detail::WriteMatrixElement(out, mat(i, j));
					out << " ";
				}
				out << std::endl;
			}
			break;
		case Format::CSV:
			for (int i = 0; i < mat.rows(); ++i) {
				for (int j = 0; j < mat.cols(); ++j) {
					if constexpr (is_std_complex<Type>::value) {
						std::ostringstream cell;
						TextIO::ApplyClassicFormat(cell, precision);
						Detail::WriteMatrixElement(cell, mat(i, j));
						out << CsvUtils::Escape(cell.str());
					} else {
						Detail::WriteMatrixElement(out, mat(i, j));
					}
					if (j < mat.cols() - 1) out << ",";
				}
				out << "\n";
			}
			break;
		default:
			return {false, IOError::INVALID_FORMAT, "Stream serialization requires an explicit format"};
		}

		if (out.fail())
			return {false, IOError::WRITE_FAILED, "Stream error while writing matrix"};
		return {true, IOError::OK, "Success"};
	}

	template<class Type>
	IOResult Load(std::istream& in, Matrix<Type>& outMat, Format format) {
		LoadOptions options;
		if (format == Format::Text || format == Format::CSV)
			options.max_allocation_bytes = std::numeric_limits<std::size_t>::max(); // memory follows the data read
		return Load(in, outMat, format, options);
	}

	template<class Type>
	IOResult Load(std::istream& in, Matrix<Type>& outMat, Format format, const LoadOptions& options) {
		if (format == Format::Binary) {
			if constexpr (Detail::BinaryScalarTypeFor<Type>() != BinaryScalarType::Unknown)
				return LoadBinary(in, outMat, options);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Unsupported Matrix binary scalar");
		}
		if (format == Format::JSON) {
			if constexpr (std::is_floating_point_v<Type>)
				return LoadJson(in, outMat, options);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Matrix JSON requires real floating-point scalars");
		}
		if (format == Format::Text)
			return Detail::ReadMatrixText(in, outMat, options.max_allocation_bytes);
		if (format == Format::CSV) {
			const auto result = Detail::ReadMatrixCSV(in, outMat, options.max_allocation_bytes);
			if (result)
				in.clear(in.rdstate() & ~std::ios::failbit);
			return result;
		}
		return {false, IOError::INVALID_FORMAT, "Stream deserialization requires an explicit format"};
	}

	template<class Type>
	IOResult Save(const Matrix<Type>& mat, const std::string& filename, Format format = Format::Auto) {
		const auto validation = Detail::ValidateSaveFilename(filename);
		if (!validation.success) return validation;
		const Format resolvedFormat = format == Format::Auto ? DetectFormatFromPath(filename) : format;
		switch (resolvedFormat)
		{
		case Format::Text:
			return (SaveMatrixToFile(mat, filename)).WithFile(filename);
		case Format::CSV:
			return (SaveMatrixToCSV(mat, filename)).WithFile(filename);
		case Format::Binary:
			if constexpr (Detail::BinaryScalarTypeFor<Type>() != BinaryScalarType::Unknown)
				return (SaveBinary(mat, filename)).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Unsupported Matrix binary scalar").WithFile(filename);
		case Format::JSON:
			if constexpr (std::is_floating_point_v<Type>)
				return (SaveJson(mat, filename, SaveOptions{})).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Matrix JSON requires real floating-point scalars").WithFile(filename);
		case Format::Auto:
		default:
			return IOResult{false, IOError::INVALID_FORMAT, "Could not infer serialization format from " + filename}.WithFile(filename);
		}
	}

	template<class Type>
	IOResult Save(const Matrix<Type>& mat, const std::string& filename, const SaveOptions& options, Format format = Format::Auto) {
		const auto validation = Detail::ValidateSaveFilename(filename);
		if (!validation.success) return validation;
		const Format resolvedFormat = format == Format::Auto ? DetectFormatFromPath(filename) : format;
		if (resolvedFormat == Format::JSON) {
			if constexpr (std::is_floating_point_v<Type>)
				return (SaveJson(mat, filename, options)).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Matrix JSON requires real floating-point scalars").WithFile(filename);
		}
		if (resolvedFormat == Format::Auto)
			return IOResult{false, IOError::INVALID_FORMAT, "Could not infer serialization format from " + filename}.WithFile(filename);

		if (resolvedFormat == Format::Binary) {
			if constexpr (Detail::BinaryScalarTypeFor<Type>() != BinaryScalarType::Unknown)
				return (SaveBinary(mat, filename, options)).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Unsupported Matrix binary scalar").WithFile(filename);
		}

		if (resolvedFormat != Format::Text && resolvedFormat != Format::CSV)
			return SerializeFailure(IOError::INVALID_FORMAT, "Matrix persistence requires Text, CSV, JSON or Binary format").WithFile(filename);
		if (options.precision < 0)
			return SerializeFailure(IOError::INVALID_PARAMETERS, "Text precision must be zero (automatic) or positive").WithFile(filename);
		const std::ios::openmode mode = std::ios::openmode{};
		std::ofstream file(filename, mode);
		TextIO::ApplyClassicFormat(file);
		if (!file.is_open())
			return IOResult{false, IOError::FILE_NOT_OPENED, "Could not create file " + filename + " for writing", filename}.WithFile(filename);

		return FinishOutputFile(file, filename, Save(file, mat, resolvedFormat, options));
	}

	template<class Type>
	IOResult Load(const std::string& filename, Matrix<Type>& outMat, Format format = Format::Auto) {
		const Format resolvedFormat = format == Format::Auto ? DetectFormatFromPath(filename) : format;
		switch (resolvedFormat)
		{
		case Format::Text:
			return (LoadMatrixFromFile(filename, outMat)).WithFile(filename);
		case Format::CSV:
			return (LoadMatrixFromCSV(filename, outMat)).WithFile(filename);
		case Format::Binary:
			if constexpr (Detail::BinaryScalarTypeFor<Type>() != BinaryScalarType::Unknown)
				return (LoadBinary(filename, outMat)).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Unsupported Matrix binary scalar").WithFile(filename);
		case Format::JSON:
			if constexpr (std::is_floating_point_v<Type>)
				return (LoadJson(filename, outMat, LoadOptions{})).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Matrix JSON requires real floating-point scalars").WithFile(filename);
		case Format::Auto:
		default:
			return IOResult{false, IOError::INVALID_FORMAT, "Could not infer serialization format from " + filename}.WithFile(filename);
		}
	}

	template<class Type>
	IOResult Load(const std::string& filename, Matrix<Type>& outMat, const LoadOptions& options, Format format = Format::Auto) {
		const Format resolvedFormat = format == Format::Auto ? DetectFormatFromPath(filename) : format;
		if (resolvedFormat == Format::JSON) {
			if constexpr (std::is_floating_point_v<Type>)
				return (LoadJson(filename, outMat, options)).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Matrix JSON requires real floating-point scalars").WithFile(filename);
		}
		if (resolvedFormat == Format::Binary) {
			if constexpr (Detail::BinaryScalarTypeFor<Type>() != BinaryScalarType::Unknown)
				return (LoadBinary(filename, outMat, options)).WithFile(filename);
			else
				return SerializeFailure(IOError::UNSUPPORTED_SCALAR, "Unsupported Matrix binary scalar").WithFile(filename);
		}
		if (resolvedFormat != Format::Text && resolvedFormat != Format::CSV)
			return IOResult{false, IOError::INVALID_FORMAT, "Could not infer serialization format from " + filename}.WithFile(filename);
		std::ifstream file(filename);
		if (!file.is_open())
			return SerializeFailure(IOError::FILE_NOT_OPENED, "Could not open matrix file").WithFile(filename);
		return InputResult(file, Load(file, outMat, resolvedFormat, options), filename);
	}

} // namespace Persistence
} // namespace MML

#endif // MML_MATRIX_IO_H
