#include <Rcpp.h>
using namespace Rcpp;

// ==========================================================
// 运用线性代数的工具函数
// ==========================================================

//' @title Matrix Transpose (Pure C++)
//' @description Manually computes the transpose of a matrix without using external libraries.
//' @param X Input matrix.
//' @return Transposed matrix.
//' @examples
//' \dontrun{
//' X <- matrix(1:6, nrow = 2, ncol = 3)
//' Xt <- manual_transpose(X)
//' print(Xt)
//' # Compare with base R
//' all.equal(Xt, t(X))
//' }
//' @export
// [[Rcpp::export]]
NumericMatrix manual_transpose(NumericMatrix X) {
 int n = X.nrow();
 int p = X.ncol();
 NumericMatrix Xt(p, n);
 for(int i = 0; i < n; ++i) {
   for(int j = 0; j < p; ++j) {
     Xt(j, i) = X(i, j);
   }
 }
 return Xt;
}

//' @title Matrix Multiplication (Pure C++)
//' @description Manually computes the matrix product A * B using a triple loop.
//' @param A First matrix (n x k).
//' @param B Second matrix (k x m).
//' @return Resulting matrix (n x m).
//' @examples
//' \dontrun{
//' A <- matrix(1:4, 2, 2)
//' B <- matrix(5:8, 2, 2)
//' C <- manual_mat_mult(A, B)
//' print(C)
//' # Compare with base R
//' all.equal(C, A %*% B)
//' }
//' @export
// [[Rcpp::export]]
NumericMatrix manual_mat_mult(NumericMatrix A, NumericMatrix B) {
 int n = A.nrow();
 int k = A.ncol();
 int m = B.ncol();
 
 if (B.nrow() != k) stop("Matrix dimensions do not match for multiplication");
 
 NumericMatrix C(n, m);
 // 三重循环：矩阵乘法的标准实现
 for(int i = 0; i < n; ++i) {
   for(int j = 0; j < m; ++j) {
     double sum = 0;
     for(int l = 0; l < k; ++l) {
       sum += A(i, l) * B(l, j);
     }
     C(i, j) = sum;
   }
 }
 return C;
}

//' @title Matrix Inversion Helper
//' @description Calls R's base::solve() from C++ to ensure numerical stability for inversion.
//' @param A Square matrix.
//' @return Inverse of A.
//' @examples
//' \dontrun{
//' A <- matrix(c(4, 7, 2, 6), 2, 2)
//' invA <- call_r_solve(A)
//' print(invA)
//' # Check inverse property
//' round(A %*% invA, 10) # Should be Identity matrix
//' }
//' @export
// [[Rcpp::export]]
NumericMatrix call_r_solve(NumericMatrix A) {
 Environment base("package:base");
 Function solve = base["solve"];
 return solve(A);
}

// ==========================================================
// APM 核心算法
// ==========================================================

//' @title Compute Projection Matrix (Pure Rcpp)
//' @description Computes P = K * (K'K)^-1 * K' using manual matrix operations.
//' @param K The factor matrix.
//' @return The projection matrix P.
//' @examples
//' \dontrun{
//' K <- matrix(rnorm(20), 10, 2) # 10x2 factor matrix
//' P <- compute_projection_pure(K)
//' dim(P) # Should be 10x10
//' # Check idempotence (P %*% P should be P)
//' all.equal(P %*% P, P)
//' }
//' @export
// [[Rcpp::export]]
NumericMatrix compute_projection_pure(NumericMatrix K) {
 // 1. Calculate K'
 NumericMatrix Kt = manual_transpose(K);
 
 // 2. Calculate Gram Matrix: G = K' * K
 NumericMatrix G = manual_mat_mult(Kt, K);
 
 // 3. Invert G: invG = (K'K)^-1
 NumericMatrix invG = call_r_solve(G);
 
 // 4. Calculate Intermediate: M = K * invG
 NumericMatrix M = manual_mat_mult(K, invG);
 
 // 5. Final Projection: P = M * K'
 NumericMatrix P = manual_mat_mult(M, Kt);
 
 return P;
}

//' @title Aggregated Projection Method Core (Pure Rcpp)
//' @description The main driver function that aggregates projection matrices from all groups.
//' @param K_list A list of group factor matrices.
//' @return The aggregated projection matrix Psi.
//' @examples
//' \dontrun{
//' # Create a list of 3 random factor matrices
//' K_list <- list(
//'   matrix(rnorm(50), 10, 5),
//'   matrix(rnorm(50), 10, 5),
//'   matrix(rnorm(50), 10, 5)
//' )
//' Psi <- apm_cpp_pure(K_list)
//' print(dim(Psi)) # 10x10
//' print(mean(Psi))
//' }
//' @export
// [[Rcpp::export]]
NumericMatrix apm_cpp_pure(List K_list) {
 int M = K_list.size();
 if (M == 0) stop("Input list is empty");
 
 // Get dimensions from first element
 NumericMatrix K1 = K_list[0];
 int T = K1.nrow();
 
 // Initialize Psi with zeros
 NumericMatrix Psi(T, T); 
 
 // Loop over all groups
 for(int m = 0; m < M; ++m) {
   NumericMatrix K = K_list[m];
   
   // Compute P_m
   NumericMatrix P = compute_projection_pure(K);
   
   // Accumulate P into Psi
   for(int i = 0; i < T; ++i) {
     for(int j = 0; j < T; ++j) {
       Psi(i, j) += P(i, j);
     }
   }
 }
 
 // Average Psi
 for(int i = 0; i < T; ++i) {
   for(int j = 0; j < T; ++j) {
     Psi(i, j) /= M;
   }
 }
 
 return Psi;
}