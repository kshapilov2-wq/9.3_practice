
#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <random>
#include <string>

using namespace std;

// псевдонимы
using Vector = vector<double>;
using Matrix = vector<Vector>;

// ---------------- Вспомогательные функции ----------------

// Единичная матрица размера n×n
Matrix identityMatrix(int n) {
	Matrix I(n, Vector(n, 0.0));
	for (int i = 0; i < n; ++i) I[i][i] = 1.0;
	return I;
}

// Печать вектора 
void printVector(const Vector &v, const string &name) {
	cout << name << ":\n";
	cout << fixed << setprecision(10);
	for (double x : v) cout << setw(16) << x << " ";
	cout << "\n\n";
}

// Печать матрицы 
void printMatrix(const Matrix &A, const string &name) {
	cout << name << ":\n";
	cout << fixed << setprecision(10);
	for (const auto &row : A) {
		for (double x : row) cout << setw(16) << x << " ";
		cout << "\n";
	}
	cout << "\n";
}

// Перемножение матриц C = A * B
Matrix multiply(const Matrix &A, const Matrix &B) {
	int n = (int)A.size();
	int m = (int)B[0].size();
	int k = (int)B.size();
	Matrix C(n, Vector(m, 0.0));

	for (int i = 0; i < n; ++i) {
		for (int p = 0; p < k; ++p) {
			double aip = A[i][p];
			for (int j = 0; j < m; ++j) {
				C[i][j] += aip * B[p][j];
			}
		}
	}
	return C;
}

// Транспонирование матрицы
Matrix transpose(const Matrix &A) {
	int n = (int)A.size();
	Matrix AT(n, Vector(n, 0.0));
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j)
			AT[j][i] = A[i][j];
	return AT;
}

// Норма вне диагонали (для критерия остановки QR-итерации)
double offDiagonalNorm(const Matrix &A) {
	int n = (int)A.size();
	double sum = 0.0;
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j)
			if (i != j) sum += A[i][j] * A[i][j];
	return std::sqrt(sum);
}

// ---------------- QR-разложение (отражения Хаусхолдера) ----------------
//
// Реализуем QR-разложение A = QR, где Q — ортогональная, R — верхнетреугольная.
// Используется метод отражений Хаусхолдера.
//
void qrDecompositionHouseholder(const Matrix &A, Matrix &Q, Matrix &R) {
	int n = (int)A.size();

	// Начинаем с R = A, Qtemp = I.
	R = A;
	Matrix Qtemp = identityMatrix(n);

	// По очереди обнуляем элементы ниже диагонали в каждом столбце.
	for (int k = 0; k < n; ++k) {
		// Берём "хвост" столбца k, начиная с диагонального элемента.
		int m = n - k;
		Vector x(m, 0.0);
		for (int i = 0; i < m; ++i)
			x[i] = R[k + i][k];

		// Норма вектора x.
		double normx = 0.0;
		for (int i = 0; i < m; ++i) normx += x[i] * x[i];
		normx = std::sqrt(normx);
		if (normx < 1e-15) continue; // столбец уже почти вырожден

		// Строим вектор отражения: v = x + sign(x0) * ||x|| * e1.
		double sign = (x[0] >= 0.0) ? 1.0 : -1.0;
		x[0] += sign * normx;

		// Нормируем v.
		double vnorm = 0.0;
		for (int i = 0; i < m; ++i) vnorm += x[i] * x[i];
		vnorm = std::sqrt(vnorm);
		if (vnorm < 1e-15) continue;
		for (int i = 0; i < m; ++i) x[i] /= vnorm;

		// Расширяем v до размера n (вверху — нули).
		Vector v(n, 0.0);
		for (int i = 0; i < m; ++i) v[k + i] = x[i];

		// Применяем отражение к R
		for (int j = k; j < n; ++j) {
			double dot = 0.0;
			for (int i = k; i < n; ++i)
				dot += v[i] * R[i][j];
			for (int i = k; i < n; ++i)
				R[i][j] -= 2.0 * v[i] * dot;
		}

		// Накопление ортогональной матрицы Qtemp
		for (int j = 0; j < n; ++j) {
			double dot = 0.0;
			for (int i = k; i < n; ++i)
				dot += v[i] * Qtemp[i][j];
			for (int i = k; i < n; ++i)
				Qtemp[i][j] -= 2.0 * v[i] * dot;
		}
	}

	// Итоговая Q — транспонированная Qtemp (так как мы множили слева).
	Q = transpose(Qtemp);
}

// ---------------- Базовый QR-алгоритм ----------------
//
// Классическая схема:
//   A_k = Q_k*R_k,
//   A_{k+1} = R_k*Q_k.
// При k -> inf диагональные элементы A_k -> собственные значения.
// Сходимость контролируем по норме вне диагонали.
//
void qrAlgorithmBasic(const Matrix &A,
	Vector &eigenvalues,
	int &iterations,
	int maxIter = 5000,
	double eps = 1e-10,
	bool verbose = false,
	int verbose_iters = 5,
	const string &name = "A") {
	int n = (int)A.size();
	Matrix Ak = A;
	iterations = 0;

	// Вывод начальной матрицы и её нормы.
	if (verbose) {
		cout << "=== Базовый QR-алгоритм для матрицы " << name << " ===\n";
		printMatrix(Ak, "A^(0)");
		cout << "Норма вне диагонали A^(0): " << offDiagonalNorm(Ak) << "\n\n";
	}

	for (int k = 0; k < maxIter; ++k) {
		Matrix Q, R;
		qrDecompositionHouseholder(Ak, Q, R); // A_k = Q_k*R_k
		Ak = multiply(R, Q);                  // A_{k+1} = R_k*Q_k

		++iterations;
		double off = offDiagonalNorm(Ak);

		// Для первых итераций печатаем промежуточные матрицы.
		if (verbose && k + 1 <= verbose_iters) {
			cout << "--- Итерация " << (k + 1) << " (базовый QR) ---\n";
			printMatrix(Ak, "A^(" + to_string(k + 1) + ")");
			cout << "Норма вне диагонали: " << off << "\n\n";
		}

		if (off < eps) break; // критерий остановки
	}

	// Собственные значения — диагональ предельной матрицы.
	eigenvalues.assign(n, 0.0);
	for (int i = 0; i < n; ++i)
		eigenvalues[i] = Ak[i][i];

	if (verbose) {
		cout << "Базовый QR-алгоритм завершён, итераций: "
			<< iterations << "\n\n";
	}
}

// ---------------- Ускоренный QR-алгоритм со сдвигами ----------------
//
// вместо A_k делаем QR-разложение матрицы со сдвигом 
// затем выполняем обратный сдвиг

void qrAlgorithmShifted(const Matrix &A,
	Vector &eigenvalues,
	int &iterations,
	int maxIter = 5000,
	double eps = 1e-10,
	bool verbose = false,
	int verbose_iters = 5,
	const string &name = "A") {
	int n = (int)A.size();
	Matrix Ak = A;
	iterations = 0;

	if (verbose) {
		cout << "=== Ускоренный QR-алгоритм со сдвигами для матрицы "
			<< name << " ===\n";
		printMatrix(Ak, "A^(0)");
		cout << "Норма вне диагонали A^(0): " << offDiagonalNorm(Ak) << "\n\n";
	}

	for (int k = 0; k < maxIter; ++k) {
		double off = offDiagonalNorm(Ak);
		if (off < eps) break; // матрица уже почти диагональна

		// Выбор сдвига: мю = последний диагональный элемент A_k.
		double mu = Ak[n - 1][n - 1];

		// Строим матрицу B = A_k − мю*E.
		Matrix B = Ak;
		for (int i = 0; i < n; ++i)
			B[i][i] -= mu;

		// QR-разложение B = QR.
		Matrix Q, R;
		qrDecompositionHouseholder(B, Q, R);

		// Обратный сдвиг: A_{k+1} = RQ + мю*E.
		Ak = multiply(R, Q);
		for (int i = 0; i < n; ++i)
			Ak[i][i] += mu;

		++iterations;

		if (verbose && iterations <= verbose_iters) {
			cout << "--- Итерация " << iterations
				<< " (QR со сдвигом μ = " << mu << ") ---\n";
			printMatrix(Ak, "A^(" + to_string(iterations) + ")");
			cout << "Норма вне диагонали: " << offDiagonalNorm(Ak) << "\n\n";
		}
	}

	// Собственные значения — диагональ итоговой матрицы.
	eigenvalues.assign((int)Ak.size(), 0.0);
	for (int i = 0; i < (int)Ak.size(); ++i)
		eigenvalues[i] = Ak[i][i];

	if (verbose) {
		cout << "Ускоренный QR-алгоритм со сдвигами завершён, итераций: "
			<< iterations << "\n\n";
	}
}

// ---------------- Примеры SPD-матриц -------------------------------

// Фиксированный пример 4×4 (симметричная положительно определённая)
Matrix makeSPDExample() {
	Matrix A = {
		{ 6.0,  2.0,  1.0,  1.0 },
		{ 2.0,  5.0,  2.0,  1.0 },
		{ 1.0,  2.0,  4.0,  2.0 },
		{ 1.0,  1.0,  2.0,  3.0 }
	};
	return A;
}

// Генерация случайной SPD-матрицы: B = Cᵀ*C + nE
Matrix makeRandomSPD(int n, unsigned seed = 777) {
	std::mt19937 gen(seed);
	std::uniform_real_distribution<double> dist(-2.0, 2.0);

	// Произвольная матрица C
	Matrix C(n, Vector(n, 0.0));
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j)
			C[i][j] = dist(gen);

	// B = Cᵀ*C — симметричная неотрицательно определённая
	Matrix B(n, Vector(n, 0.0));
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j) {
			double s = 0.0;
			for (int k = 0; k < n; ++k)
				s += C[k][i] * C[k][j];
			B[i][j] = s;
		}

	// Добавляем nE, чтобы матрица стала строго положительно определённой.
	for (int i = 0; i < n; ++i)
		B[i][i] += n;

	return B;
}

// ---------------- main ----------------

int main() {
	setlocale(LC_ALL, "Russian");
	cout << "QR-алгоритм для полной проблемы "
		"собственных значений\n\n";

	int maxIter = 5000;
	double eps = 1e-10;

	// -------- Пример 1: фиксированная SPD-матрица A --------
	Matrix A = makeSPDExample();
	printMatrix(A, "Матрица A (симметричная положительно определённая)");

	Vector eval_basic_A, eval_shift_A;
	int it_basic_A = 0, it_shift_A = 0;

	// Базовый QR с выводом первых 5 итераций
	qrAlgorithmBasic(A, eval_basic_A, it_basic_A,
		maxIter, eps, true, 5, "A");

	// QR-алгоритм со сдвигами (также выводим первые 5 итераций)
	qrAlgorithmShifted(A, eval_shift_A, it_shift_A,
		maxIter, eps, true, 5, "A");

	// Сортируем собственные значения для удобства сравнения
	Vector eval_basic_A_sorted = eval_basic_A;
	Vector eval_shift_A_sorted = eval_shift_A;
	sort(eval_basic_A_sorted.begin(), eval_basic_A_sorted.end());
	sort(eval_shift_A_sorted.begin(), eval_shift_A_sorted.end());

	cout << "Итоговые результаты для матрицы A:\n\n";

	cout << "1) Базовый QR-алгоритм\n";
	cout << "   Число итераций: " << it_basic_A << "\n";
	printVector(eval_basic_A_sorted, "   Собственные значения (отсортированы)");

	cout << "2) Ускоренный QR-алгоритм со сдвигами\n";
	cout << "   Число итераций: " << it_shift_A << "\n";
	printVector(eval_shift_A_sorted, "   Собственные значения (отсортированы)");

	cout << "Замечание: для SPD-матрицы все собственные значения положительны,\n"
		<< "и результаты двух методов практически совпадают (погрешность eps).\n\n";

	// -------- Пример 2: случайная SPD-матрица B --------
	int n = 4;
	Matrix B = makeRandomSPD(n, 777);
	printMatrix(B, "Случайная симметричная положительно определённая матрица B");

	Vector eval_basic_B, eval_shift_B;
	int it_basic_B = 0, it_shift_B = 0;

	qrAlgorithmBasic(B, eval_basic_B, it_basic_B,
		maxIter, eps, true, 5, "B");

	qrAlgorithmShifted(B, eval_shift_B, it_shift_B,
		maxIter, eps, true, 5, "B");

	Vector eval_basic_B_sorted = eval_basic_B;
	Vector eval_shift_B_sorted = eval_shift_B;
	sort(eval_basic_B_sorted.begin(), eval_basic_B_sorted.end());
	sort(eval_shift_B_sorted.begin(), eval_shift_B_sorted.end());

	cout << "Итоговые результаты для матрицы B:\n\n";

	cout << "1) Базовый QR-алгоритм (B)\n";
	cout << "   Число итераций: " << it_basic_B << "\n";
	printVector(eval_basic_B_sorted, "   Собственные значения B (отсортированы)");

	cout << "2) Ускоренный QR-алгоритм со сдвигами (B)\n";
	cout << "   Число итераций: " << it_shift_B << "\n";
	printVector(eval_shift_B_sorted, "   Собственные значения B (отсортированы)");

	cout << "Для матрицы B метод со сдвигами требует меньше итераций, чем базовый,\n"
		<< "что соответствует теории ускорения QR-алгоритма.\n";

	return 0;
}
