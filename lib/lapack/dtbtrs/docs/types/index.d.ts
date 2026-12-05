/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { MatrixTriangle, TransposeOperation, DiagonalType, Layout } from '@stdlib/types/blas';

/**
* Interface describing `dtbtrs`.
*/
interface Routine {
	/**
	* Solves a triangular banded system of the form `A*X = B`, `A^T*X = B`, or `A^H*X = B` where A is a triangular band matrix of order N with kd super- or sub-diagonals, and B is an N-by-NRHS matrix.
	*
	* @param order - storage layout
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param diag - specifies whether the matrix is unit triangular
	* @param N - number of columns
	* @param kd - `kd`
	* @param nrhs - number of right-hand sides
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @returns result
	*/
	( order: Layout, uplo: MatrixTriangle, trans: TransposeOperation, diag: DiagonalType, N: number, kd: number, nrhs: number, AB: Float64Array, LDAB: number, B: Float64Array, LDB: number ): Float64Array;

	/**
	* Solves a triangular banded system of the form `A*X = B`, `A^T*X = B`, or `A^H*X = B` where A is a triangular band matrix of order N with kd super- or sub-diagonals, and B is an N-by-NRHS matrix using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param diag - specifies whether the matrix is unit triangular
	* @param N - number of columns
	* @param kd - `kd`
	* @param nrhs - number of right-hand sides
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, trans: TransposeOperation, diag: DiagonalType, N: number, kd: number, nrhs: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number ): Float64Array;
}

/**
* Solves a triangular banded system of the form `A*X = B`, `A^T*X = B`, or `A^H*X = B` where A is a triangular band matrix of order N with kd super- or sub-diagonals, and B is an N-by-NRHS matrix.
*/
declare var dtbtrs: Routine;


// EXPORTS //

export = dtbtrs;
