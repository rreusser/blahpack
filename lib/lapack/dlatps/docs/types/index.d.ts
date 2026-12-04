/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { MatrixTriangle, TransposeOperation, DiagonalType } from '@stdlib/types/blas';

/**
* Interface describing `dlatps`.
*/
interface Routine {
	/**
	* Solves a triangular system with scaling to prevent overflow, where the matrix is in packed storage.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param diag - specifies whether the matrix is unit triangular
	* @param normin - `normin`
	* @param N - number of columns
	* @param AP - `AP`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param scale - `scale`
	* @param CNORM - `CNORM`
	* @param strideCNORM - stride of `CNORM`
	* @returns result
	*/
	( uplo: MatrixTriangle, trans: TransposeOperation, diag: DiagonalType, normin: string, N: number, AP: Float64Array, x: Float64Array, strideX: number, scale: number, CNORM: Float64Array, strideCNORM: number ): Float64Array;

	/**
	* Solves a triangular system with scaling to prevent overflow, where the matrix is in packed storage using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param diag - specifies whether the matrix is unit triangular
	* @param normin - `normin`
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param scale - `scale`
	* @param CNORM - `CNORM`
	* @param strideCNORM - stride of `CNORM`
	* @param offsetCNORM - starting index for `CNORM`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, trans: TransposeOperation, diag: DiagonalType, normin: string, N: number, AP: Float64Array, strideAP: number, offsetAP: number, x: Float64Array, strideX: number, offsetX: number, scale: number, CNORM: Float64Array, strideCNORM: number, offsetCNORM: number ): Float64Array;
}

/**
* Solves a triangular system with scaling to prevent overflow, where the matrix is in packed storage.
*/
declare var dlatps: Routine;


// EXPORTS //

export = dlatps;
