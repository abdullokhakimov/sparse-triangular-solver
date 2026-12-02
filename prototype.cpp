#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <limits>

struct TestCaseMatrixSolution {
  std::string name;
  std::vector<std::vector<double>> L;
  std::vector<double> b;
  std::vector<double> expected;
};

struct CSR {
	std::vector<double> values;
	std::vector<int> col_indices;
	std::vector<int> row_ptr;

	int rowsSize;
	int colsSize;
};

struct TestCaseMatrixToCSR {
	std::string name;
  std::vector<std::vector<double>> matrix;
  std::vector<double> expected_values;
  std::vector<int> expected_col_indices;
  std::vector<int> expected_row_ptr;
};

struct TestCaseInvalidCSR {
    std::string name;
    CSR matrix;
    std::vector<double> b;
};

struct TestResidual {
    std::string name;
    std::vector<std::vector<double>> L;
    std::vector<double> x_expected;
};

std::vector<double> solver(const std::vector<std::vector<double>>& L, const std::vector<double>& b){
	std::vector<double> x(b.size(), 0);

	for(int i = 0; i < L.size(); i++){
		double sum = 0;
		for(int j = 0; j < i; j++){
			sum += L[i][j]*x[j];
		}
		x[i] = (b[i] - sum) / L[i][i];
	}

	return x;
}

void validateCSR(const CSR& csr, const std::vector<double>& b){
	// Sizes
  if (csr.rowsSize <= 0 || csr.colsSize <= 0) {
    throw std::invalid_argument("Matrix dimensions must be positive");
  }

  if (csr.rowsSize != csr.colsSize) {
    throw std::invalid_argument("Matrix must be square");
  }

  const int n = csr.rowsSize;
  const int nnz = csr.values.size();

  if (b.size() != n) {
    throw std::invalid_argument("Vector b has incorrect size");
  }

  // Arrays' lengths
  if (csr.col_indices.size() != nnz) {
    throw std::invalid_argument(
      "values and col_indices must have equal sizes"
    );
  }

  if (csr.row_ptr.size() != n + 1) {
    throw std::invalid_argument("row_ptr must contain n + 1 elements");
  }

	for (int i = 0; i < csr.row_ptr.size(); ++i) {
    const int offset = csr.row_ptr[i];

    if (offset < 0 || offset > nnz) {
      throw std::invalid_argument("row_ptr offset is out of range");
    }

    if (i > 0 && offset < csr.row_ptr[i - 1]) {
      throw std::invalid_argument("row_ptr must be nondecreasing");
    }
  }

	if (csr.row_ptr.front() != 0) {
    throw std::invalid_argument("row_ptr must start with zero");
  }

  if (csr.row_ptr.back() != nnz) {
    throw std::invalid_argument("row_ptr must end with nnz");
  }

  for (double value : b) {
    if (!std::isfinite(value)) {
      throw std::invalid_argument("Vector b values must be finite");
    }
  }

	// Content of every row
  for (int row = 0; row < csr.rowsSize; ++row) {
    const int start = csr.row_ptr[row];
    const int end = csr.row_ptr[row + 1];

    int previousCol = -1;
    bool hasDiagonal = false;

    for (int k = start; k < end; ++k) {
      const int col = csr.col_indices[k];
      const double value = csr.values[k];

      if (col < 0 || col >= csr.colsSize) {
        throw std::invalid_argument("Column index is out of range");
      }

      if (col <= previousCol) {
        throw std::invalid_argument(
          "Column indices must strictly increase within each row"
      	);
      }
      
			previousCol = col;

      if (col > row) {
        throw std::invalid_argument("Matrix must be lower triangular");
      }

      if (!std::isfinite(value)) {
        throw std::invalid_argument("Matrix values must be finite");
      }

      if (col == row) {
        if (value == 0.0) {
          throw std::invalid_argument("Diagonal must be nonzero");
      	}
        hasDiagonal = true;
      }
    }

    if (!hasDiagonal) {
      throw std::invalid_argument("Each row must contain a diagonal");
    }
  }
}

std::vector<double> solverCSR(const CSR& csr, const std::vector<double>& b){
	validateCSR(csr, b);

	std::vector<double> x(b.size(), 0);

	for(int i = 0; i < (csr.row_ptr.size()-1); i++){
		int start = csr.row_ptr[i];
		int end = csr.row_ptr[i+1]-1;

		double sum = 0;
		for(int j = start; j < end; j++){
			sum += csr.values[j] * x[csr.col_indices[j]];
		}

		x[i] = (b[i] - sum) / csr.values[end];
	}

	return x;
}

bool compareTwoArrays(const std::vector<double>& array1, const std::vector<double>& array2, int* errorIndex){
	*errorIndex = -1;
	
	if(array1.size() != array2.size()) return false;
	
	for(int i = 0; i < array1.size(); i++){
		if(!std::isfinite(array1[i]) ||
       !std::isfinite(array2[i]) ||
			 fabs(array1[i] - array2[i]) > 1e-12)
		{
			*errorIndex = i;
			return false;
		}
	}
	return true;
}

CSR matrixToCSR(const std::vector<std::vector<double>>& matrix){
	if (matrix.empty()) {
	  throw std::invalid_argument("Matrix must not be empty");
  }

  if (matrix[0].empty()) {
    throw std::invalid_argument("Matrix must have at least one column");
  }

	const int rows = matrix.size();
  const int cols = matrix[0].size();

  for (const auto& row : matrix) {
      if (row.size() != cols) {
          throw std::invalid_argument(
              "All matrix rows must have the same length"
          );
      }
  }

	CSR outputMatrix{};
  outputMatrix.rowsSize = rows;
  outputMatrix.colsSize = cols;

	for(int i = 0; i < outputMatrix.rowsSize; i++){
		outputMatrix.row_ptr.push_back(outputMatrix.values.size());
		for(int j = 0; j < matrix[i].size(); j++){
			const double curr = matrix[i][j];
			if (!std::isfinite(curr)) {
          throw std::invalid_argument(
              "Matrix values must be finite"
          );
      }

      if (curr != 0.0) {
          outputMatrix.values.push_back(curr);
          outputMatrix.col_indices.push_back(j);
      }
		}
	}
	outputMatrix.row_ptr.push_back(outputMatrix.values.size());

	return outputMatrix;
}

void testMatrixSolution(const std::vector<TestCaseMatrixSolution>& tests, int* passed){
	for(const TestCaseMatrixSolution& test : tests){
		std::vector<double> solution = solver(test.L, test.b);

		int errorIndex = -1;
		bool isCorrect = compareTwoArrays(solution, test.expected, &errorIndex);

		*passed += isCorrect;

		std::cout << test.name << " correctness: ";

		if (isCorrect) {
				std::cout << "Yes\n";
		} else if (errorIndex == -1) {
				std::cout << "No. Size mismatch. Expected: "
									<< test.expected.size()
									<< ", Actual: " << solution.size() << '\n';
		} else {
				std::cout << "No. Index: " << errorIndex
									<< ", Expected: " << test.expected[errorIndex]
									<< ", Actual: " << solution[errorIndex] << '\n';
		}
	}
}

void testMatrixToCSR(const std::vector<TestCaseMatrixToCSR>& tests, int* passed){
	for(const TestCaseMatrixToCSR& test : tests){
		CSR csr = matrixToCSR(test.matrix);

		std::vector<int> errorIndex(3, -1);
		bool isValuesCorrect = (csr.values == test.expected_values);
		bool isColIndecesCorrect = (csr.col_indices == test.expected_col_indices);
		bool isRowPtrCorrect = (csr.row_ptr == test.expected_row_ptr);

		int isCorrect = (isValuesCorrect && isColIndecesCorrect && isRowPtrCorrect);
		*passed += isCorrect;

		std::cout << test.name << " correctness: ";

		if (isCorrect) {
				std::cout << "Yes\n";
		} else {
				std::cout << "No\n";

				if (!isValuesCorrect) {
						std::cout << "  values mismatch\n";
				}
				if (!isColIndecesCorrect) {
						std::cout << "  col_indices mismatch\n";
				}
				if (!isRowPtrCorrect) {
						std::cout << "  row_ptr mismatch\n";
				}
		}
	}
}

void testMatrixCSRSolution(const std::vector<TestCaseMatrixSolution>& tests, int* passed){
	for(const TestCaseMatrixSolution& test : tests){
		CSR csr = matrixToCSR(test.L);
		std::vector<double> solution = solverCSR(csr, test.b);

		int errorIndex = -1;
		bool isCorrect = compareTwoArrays(solution, test.expected, &errorIndex);

		*passed += isCorrect;

		std::cout << test.name << " correctness: ";

		if (isCorrect) {
				std::cout << "Yes\n";
		} else if (errorIndex == -1) {
				std::cout << "No. Size mismatch. Expected: "
									<< test.expected.size()
									<< ", Actual: " << solution.size() << '\n';
		} else {
				std::cout << "No. Index: " << errorIndex
									<< ", Expected: " << test.expected[errorIndex]
									<< ", Actual: " << solution[errorIndex] << '\n';
		}
	}
}

std::vector<double> residual(const CSR& csr, const std::vector<double>& x, const std::vector<double>& b){
	std::vector<double> output;

	// L*x
	for(int i = 0; i < csr.rowsSize; i++){
		const int start = csr.row_ptr[i];
		const int end = csr.row_ptr[i+1];

		double sum = 0;
		for(int j = start; j < end; j++){
			sum += csr.values[j] * x[csr.col_indices[j]];
		}
		output.push_back(sum);
	}

	// L*x - b
	for(int i = 0; i < output.size(); i++){
		output[i] -= b[i];
	}

	return output;
}

void testKnownSolution(const std::vector<TestResidual>& tests, int* passed) {
  for (const auto& test : tests) {
    std::vector<double> b(test.L.size(), 0.0);

  	for (int i = 0; i < test.L.size(); ++i) {
  	    for (int j = 0; j < test.L[i].size(); ++j) {
  	        b[i] += test.L[i][j] * test.x_expected[j];
  	    }
  	}

    CSR csr = matrixToCSR(test.L);
    std::vector<double> x = solverCSR(csr, b);

		int errorIndex = -1;
    bool solutionCorrect = compareTwoArrays(x, test.x_expected, &errorIndex);

  	std::vector<double> r = residual(csr, x, b);
    std::vector<double> r_expected(b.size(), 0.0);

    bool residualCorrect = compareTwoArrays(
      r, r_expected, &errorIndex
    );

  	bool correct = solutionCorrect && residualCorrect;
    *passed += correct;

    std::cout << test.name << '\n'
              << "  Solution: "
              << (solutionCorrect ? "PASS" : "FAIL") << '\n'
              << "  Residual: "
              << (residualCorrect ? "PASS" : "FAIL") << '\n';
    }
}

int main() {
    std::vector<TestCaseMatrixSolution> matrixSolutionTests = {
        {
            "General lower triangular",
            {
                { 2, 0,  0, 0},
                {-1, 3,  0, 0},
                { 0, 2,  4, 0},
                { 3, 0, -2, 2}
            },
            {2, 5, 0, 7},
            {1, 2, -1, 1}
        },
        {
            "Single element",
            {{4}},
            {10},
            {2.5}
        },
        {
            "Diagonal",
            {
                {2,  0, 0},
                {0, -4, 0},
                {0,  0, 5}
            },
            {3, 8, 0},
            {1.5, -2, 0}
        },
        {
            "Fractional solution",
            {
                { 4,  0, 0},
                { 2, -2, 0},
                {-1,  3, 2}
            },
            {2, 3, -2},
            {0.5, -1, 0.75}
        }
    };

		const auto& test = matrixSolutionTests[0];
		CSR csr = matrixToCSR(test.L);
		std::vector<double> x = solverCSR(csr, test.b);

		int errorIndex = -1;

		// Правильное решение должно давать нулевую невязку.
		std::vector<double> r = residual(csr, x, test.b);
		bool correctResidual = compareTwoArrays(
				r, {0, 0, 0, 0}, &errorIndex
		);

		std::cout << "Residual for correct solution: "
							<< (correctResidual ? "PASS" : "FAIL") << '\n';

		// Намеренно меняем решение.
		x[0] += 1;

		r = residual(csr, x, test.b);
		bool changedResidual = compareTwoArrays(
				r, {2, -1, 0, 3}, &errorIndex
		);

		std::cout << "Residual for changed solution: "
							<< (changedResidual ? "PASS" : "FAIL") << '\n';


    std::vector<TestCaseMatrixToCSR> matrixToCSRTests = {
        {
            "General matrix",
            {
                { 3, 0,  0,  0, 0},
                {-2, 5,  0,  0, 0},
                { 0, 0,  7,  0, 0},
                { 4, 0, -1,  2, 0},
                { 0, 6,  0, -3, 8}
            },
            {3, -2, 5, 7, 4, -1, 2, 6, -3, 8},
            {0,  0, 1, 2, 0,  2, 3, 1,  3, 4},
            {0, 1, 3, 4, 7, 10}
        },
        {
            "Rectangular matrix with empty row",
            {
                {0, 2, 0, 5},
                {0, 0, 0, 0},
                {3, 0, 0, 4}
            },
            {2, 5, 3, 4},
            {1, 3, 0, 3},
            {0, 2, 2, 4}
        }
    };

		auto makeCSR = [](std::vector<double> values,
                  std::vector<int> col_indices,
                  std::vector<int> row_ptr) {
				CSR csr{};
				csr.rowsSize = 2;
				csr.colsSize = 2;
				csr.values = values;
				csr.col_indices = col_indices;
				csr.row_ptr = row_ptr;
				return csr;
		};

		std::vector<TestCaseInvalidCSR> invalidTests = {
			{
					"Wrong b size",
					makeCSR({2, 1, 3}, {0, 0, 1}, {0, 1, 3}),
					{2}
			},
			{
					"Invalid row pointer",
					makeCSR({2, 1, 3}, {0, 0, 1}, {0, 4, 3}),
					{2, 4}
			},
			{
					"Column out of range",
					makeCSR({2, 1, 3}, {0, 2, 1}, {0, 1, 3}),
					{2, 4}
			},
			{
					"Missing diagonal",
					makeCSR({2, 1}, {0, 0}, {0, 1, 2}),
					{2, 4}
			},
			{
					"Zero diagonal",
					makeCSR({2, 1, 0}, {0, 0, 1}, {0, 1, 3}),
					{2, 4}
			},
			{
					"Above diagonal",
					makeCSR({2, 5, 1, 3}, {0, 1, 0, 1}, {0, 2, 4}),
					{2, 4}
			},
			{
					"Non-square matrix",
					[&]() {
							CSR csr = makeCSR({2, 1, 3}, {0, 0, 1}, {0, 1, 3});
							csr.colsSize = 3;
							return csr;
					}(),
					{2, 4}
			},
			{
					"Zero-size matrix",
					[&]() {
							CSR csr = makeCSR({}, {}, {0});
							csr.rowsSize = 0;
							csr.colsSize = 0;
							return csr;
					}(),
					{}
			},
			{
					"Mismatched array sizes",
					makeCSR({2, 1, 3}, {0, 0}, {0, 1, 3}),
					{2, 4}
			},
			{
					"Empty row_ptr",
					makeCSR({2, 1, 3}, {0, 0, 1}, {}),
					{2, 4}
			},
			{
					"Decreasing row_ptr",
					[&]() {
							CSR csr = makeCSR(
									{2, 1, 3, 4},
									{0, 0, 1, 2},
									{0, 3, 2, 4}
							);
							csr.rowsSize = 3;
							csr.colsSize = 3;
							return csr;
					}(),
					{2, 4, 4}
			},
			{
					"Negative column index",
					makeCSR({2, 1, 3}, {0, -1, 1}, {0, 1, 3}),
					{2, 4}
			},
			{
					"Duplicate column",
					makeCSR({2, 1, 5, 3}, {0, 0, 0, 1}, {0, 1, 4}),
					{2, 4}
			},
			{
					"Empty last row",
					makeCSR({2}, {0}, {0, 1, 1}),
					{2, 4}
			},
			{
					"NaN in values",
					makeCSR(
							{2, std::numeric_limits<double>::quiet_NaN(), 3},
							{0, 0, 1},
							{0, 1, 3}
					),
					{2, 4}
			},
			{
					"Infinity in b",
					makeCSR({2, 1, 3}, {0, 0, 1}, {0, 1, 3}),
					{2, std::numeric_limits<double>::infinity()}
			}
		};

		std::vector<TestResidual> residualTests = {
			{
				"Known solution 5x5",
				{
						{ 2,  0, 0,  0, 0},
						{-1,  3, 0,  0, 0},
						{ 0,  2, 4,  0, 0},
						{ 3,  0, 1, -2, 0},
						{ 0, -1, 0,  2, 5}
				},
				{1.5, -2.0, 0.0, 3.0, -0.5}
			}
		};

    int passedMatrixSolutionTests = 0;
    int passedMatrixToCSRTests = 0;
    int passedCSRMatrixSolutionTests = 0;
    int passedValidationTests = 0;

    try {
        std::cout << "---- Start solution tests ----\n";
        testMatrixSolution(matrixSolutionTests, &passedMatrixSolutionTests);
        std::cout << "---- Passed: "
                  << passedMatrixSolutionTests << "/"
                  << matrixSolutionTests.size() << " ----\n";

        std::cout << "---- Start matrix-to-CSR tests ----\n";
        testMatrixToCSR(matrixToCSRTests, &passedMatrixToCSRTests);
        std::cout << "---- Passed: "
                  << passedMatrixToCSRTests << "/"
                  << matrixToCSRTests.size() << " ----\n";

        std::cout << "---- Start CSR-matrix solution tests ----\n";
        testMatrixCSRSolution(matrixSolutionTests, &passedCSRMatrixSolutionTests);
        std::cout << "---- Passed: "
                  << passedCSRMatrixSolutionTests << "/"
                  << matrixSolutionTests.size() << " ----\n";
    } catch (const std::exception& error) {
        std::cerr << "Unexpected exception on valid input: "
                  << error.what() << '\n';
        return 1;
    }

    std::cout << "---- Start validation tests ----\n";
    for (const auto& test : invalidTests) {
        try {
            solverCSR(test.matrix, test.b);

            std::cout << test.name
                      << ": FAIL (invalid input was accepted)\n";
        } catch (const std::invalid_argument& error) {
            ++passedValidationTests;

            std::cout << test.name
                      << ": PASS (" << error.what() << ")\n";
        } catch (const std::exception& error) {
            std::cout << test.name
                      << ": FAIL (unexpected exception: "
                      << error.what() << ")\n";
        }
    }
    std::cout << "---- Passed: "
              << passedValidationTests << "/"
              << invalidTests.size() << " ----\n";

		int passedKnownSolutionTests = 0;
		testKnownSolution(residualTests, &passedKnownSolutionTests);

		std::cout << "Known solution tests: "
          		<< passedKnownSolutionTests << "/"
          		<< residualTests.size() << '\n';

    const bool allPassed =
        passedMatrixSolutionTests == matrixSolutionTests.size() &&
        passedMatrixToCSRTests == matrixToCSRTests.size() &&
        passedCSRMatrixSolutionTests == matrixSolutionTests.size() &&
        passedValidationTests == invalidTests.size() &&
				passedKnownSolutionTests == residualTests.size();

    return allPassed ? 0 : 1;
}