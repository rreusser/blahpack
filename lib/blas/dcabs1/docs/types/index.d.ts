/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { Complex128 } from '@stdlib/types/complex';

/**
* Interface describing `dcabs1`.
*/
interface Routine {
	/**
	* Computes the sum of the absolute values of the real and imaginary parts of a double-precision complex number.
	*
	* @param z - `z`
	* @returns result
	*/
	( z: Complex128 ): number;

	/**
	* Computes the sum of the absolute values of the real and imaginary parts of a double-precision complex number using alternative indexing semantics.
	*
	* @param z - `z`
	* @returns result
	*/
	strided( z: Complex128 ): number;
}

/**
* Computes the sum of the absolute values of the real and imaginary parts of a double-precision complex number.
*/
declare var dcabs1: Routine;


// EXPORTS //

export = dcabs1;
