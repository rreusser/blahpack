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

/**
* Interface describing `zlartg`.
*/
interface Routine {
	/**
	* Compute |re|^2 + |im|^2.
	*
	* @param f - `f`
	* @param offsetF - starting index for `F`
	* @param g - `g`
	* @param offsetG - starting index for `G`
	* @param c - `c`
	* @param offsetC - starting index for `C`
	* @param s - `s`
	* @param offsetS - starting index for `S`
	* @param r - `r`
	* @param offsetR - starting index for `R`
	* @returns result
	*/
	( f: number, offsetF: number, g: number, offsetG: number, c: number, offsetC: number, s: number, offsetS: number, r: number, offsetR: number ): void;

	/**
	* Compute |re|^2 + |im|^2 using alternative indexing semantics.
	*
	* @param f - `f`
	* @param offsetF - starting index for `F`
	* @param g - `g`
	* @param offsetG - starting index for `G`
	* @param c - `c`
	* @param offsetC - starting index for `C`
	* @param s - `s`
	* @param offsetS - starting index for `S`
	* @param r - `r`
	* @param offsetR - starting index for `R`
	* @returns result
	*/
	strided( f: number, offsetF: number, g: number, offsetG: number, c: number, offsetC: number, s: number, offsetS: number, r: number, offsetR: number ): void;
}

/**
* Compute |re|^2 + |im|^2.
*/
declare var zlartg: Routine;


// EXPORTS //

export = zlartg;
