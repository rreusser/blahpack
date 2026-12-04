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
* Interface describing `zlaqr5`.
*/
interface Routine {
	/**
	* Complex multi-shift QR sweep.
	*
	* @param v - `v`
	* @param idx - `idx`
	* @returns result
	*/
	( v: Float64Array, idx: number ): Float64Array;

	/**
	* Complex multi-shift QR sweep using alternative indexing semantics.
	*
	* @param wantt - `wantt`
	* @param wantz - `wantz`
	* @param kacc22 - `kacc22`
	* @param N - number of columns
	* @param ktop - `ktop`
	* @param kbot - `kbot`
	* @param nshfts - `nshfts`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @param H - `H`
	* @param strideH1 - stride of `H`
	* @param strideH2 - stride of `H`
	* @param offsetH - starting index for `H`
	* @param iloz - `iloz`
	* @param ihiz - `ihiz`
	* @param Z - `Z`
	* @param strideZ1 - stride of `Z`
	* @param strideZ2 - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param V - `V`
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
	* @param U - `U`
	* @param strideU1 - stride of `U`
	* @param strideU2 - stride of `U`
	* @param offsetU - starting index for `U`
	* @param nv - `nv`
	* @param WV - `WV`
	* @param strideWV1 - stride of `WV`
	* @param strideWV2 - stride of `WV`
	* @param offsetWV - starting index for `WV`
	* @param nh - `nh`
	* @param WH - `WH`
	* @param strideWH1 - stride of `WH`
	* @param strideWH2 - stride of `WH`
	* @param offsetWH - starting index for `WH`
	* @returns result
	*/
	strided( wantt: boolean, wantz: boolean, kacc22: number, N: number, ktop: number, kbot: number, nshfts: number, s: Float64Array, strideS: number, offsetS: number, H: Float64Array, strideH1: number, strideH2: number, offsetH: number, iloz: number, ihiz: number, Z: Float64Array, strideZ1: number, strideZ2: number, offsetZ: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number, U: Float64Array, strideU1: number, strideU2: number, offsetU: number, nv: number, WV: Float64Array, strideWV1: number, strideWV2: number, offsetWV: number, nh: number, WH: Float64Array, strideWH1: number, strideWH2: number, offsetWH: number ): Float64Array;
}

/**
* Complex multi-shift QR sweep.
*/
declare var zlaqr5: Routine;


// EXPORTS //

export = zlaqr5;
