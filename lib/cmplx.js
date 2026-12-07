/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Complex number arithmetic utilities.
*
* Two categories of functions:
*
* 1. **Scalar operations** (re-exported from stdlib): operate on Complex128
*    objects. Use these for occasional scalar computations outside hot loops.
*
* 2. **Indexed operations**: operate directly on a Float64Array view at a
*    given index. Use these inside hot inner loops to avoid allocating
*    Complex128 objects on every iteration.
*
* Usage (scalar):
*   var Complex128 = require('@stdlib/complex/float64/ctor');
*   var z1 = new Complex128(3, 4);
*   var z2 = new Complex128(1, 2);
*   var z3 = cmplx.mul(z1, z2);  // returns Complex128
*   var r = cmplx.abs(z1);        // returns number
*
* Usage (indexed, for hot loops on Float64Array views):
*   var reinterpret = require('@stdlib/strided/base/reinterpret-complex128');
*   var view = reinterpret(complexArray, 0);
*   var r = cmplx.absAt(view, idx);                     // |view[idx] + view[idx+1]*i|
*   cmplx.mulAt(view, outIdx, view, aIdx, view, bIdx);  // view[out] = view[a] * view[b]
*/

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import cdiv from '@stdlib/math/base/ops/cdiv/lib/index.js';
import { real, imag, hypot } from './util.js';


// INDEXED OPERATIONS //

// These operate directly on Float64Array views at specific indices,

// Avoiding allocation in hot loops.

/**
* Indexed absolute value: |view[idx] + view[idx+1]*i|.
*
* Computed by `hypot` from `lib/util.js`, which matches gfortran's runtime `ABS` of a COMPLEX*16 (libm `hypot`) bit for
* bit and is safe against underflow and overflow (tickets 0142, 0146). For the reference's `DLAPY2` use `dlapy2`, whose
* formula differs in the last bit.
*
* @param {Float64Array} arr - interleaved complex data
* @param {NonNegativeInteger} idx - Float64 index of the real part
* @returns {number} absolute value
*/
function cabsAt( arr, idx ) {
	return hypot( arr[ idx ], arr[ idx + 1 ] );
}

/**
* Absolute value of a complex number, as gfortran's runtime `ABS` of a COMPLEX*16 (see `cabsAt`).
*
* @param {Complex128} z - complex number
* @returns {number} absolute value
*/
function cabs( z ) {
	return hypot( real( z ), imag( z ) );
}

/**
* Indexed DCABS1: |view[idx]| + |view[idx+1]|.
*
* @param {Float64Array} arr - interleaved complex data
* @param {NonNegativeInteger} idx - Float64 index of the real part
* @returns {number} sum of absolute values
*/
function cabs1At( arr, idx ) {
	return Math.abs( arr[ idx ] ) + Math.abs( arr[ idx + 1 ] );
}

/**
* Indexed complex multiply: out[oi] = a[ai] * b[bi].
*
* @param {Float64Array} out - output array
* @param {NonNegativeInteger} oi - Float64 index for output
* @param {Float64Array} a - first operand array
* @param {NonNegativeInteger} ai - Float64 index for a
* @param {Float64Array} b - second operand array
* @param {NonNegativeInteger} bi - Float64 index for b
*/
function cmulAt( out, oi, a, ai, b, bi ) {
	const ar = a[ ai ];
	const aim = a[ ai + 1 ];
	const br = b[ bi ];
	const bim = b[ bi + 1 ];
	out[ oi ] = ar * br - aim * bim;
	out[ oi + 1 ] = ar * bim + aim * br;
}

/**
* Indexed complex divide: out[oi] = a[ai] / b[bi].
*
* Uses Smith's formula for numerical stability.
*
* @param {(Float64Array|Array<number>)} out - output array
* @param {NonNegativeInteger} oi - Float64 index for output
* @param {Collection<number>} a - numerator array
* @param {NonNegativeInteger} ai - Float64 index for a
* @param {Collection<number>} b - denominator array
* @param {NonNegativeInteger} bi - Float64 index for b
*/
function cdivAt( out, oi, a, ai, b, bi ) {
	const ar = a[ ai ];
	const aim = a[ ai + 1 ];
	const br = b[ bi ];
	const bim = b[ bi + 1 ];
	let r, d;
	if ( Math.abs( bim ) <= Math.abs( br ) ) {
		r = bim / br;
		d = br + bim * r;
		out[ oi ] = ( ar + aim * r ) / d;
		out[ oi + 1 ] = ( aim - ar * r ) / d;
	} else {
		r = br / bim;
		d = bim + br * r;
		out[ oi ] = ( ar * r + aim ) / d;
		out[ oi + 1 ] = ( aim * r - ar ) / d;
	}
}


// The scalar operations stdlib implements in a line each, with its operation
// order (so the results are bit-identical; cmplx.test.js compares them).

/**
* Multiplies two complex numbers (`@stdlib/complex/float64/base/mul`).
*
* @private
* @param {Complex128} z1 - first factor
* @param {Complex128} z2 - second factor
* @returns {Complex128} product
*/
function cmul( z1, z2 ) {
	return new Complex128( ( z1.re * z2.re ) - ( z1.im * z2.im ), ( z1.re * z2.im ) + ( z1.im * z2.re ) );
}

/**
* Adds two complex numbers (`@stdlib/complex/float64/base/add`).
*
* @private
* @param {Complex128} z1 - first term
* @param {Complex128} z2 - second term
* @returns {Complex128} sum
*/
function cadd( z1, z2 ) {
	return new Complex128( z1.re + z2.re, z1.im + z2.im );
}

/**
* Subtracts two complex numbers (`@stdlib/math/base/ops/csub`).
*
* @private
* @param {Complex128} z1 - minuend
* @param {Complex128} z2 - subtrahend
* @returns {Complex128} difference
*/
function csub( z1, z2 ) {
	return new Complex128( z1.re - z2.re, z1.im - z2.im );
}

/**
* Negates a complex number (`@stdlib/math/base/ops/cneg`).
*
* @private
* @param {Complex128} z - complex number
* @returns {Complex128} negation
*/
function cneg( z ) {
	return new Complex128( -z.re, -z.im );
}

/**
* Returns the conjugate of a complex number (`@stdlib/complex/float64/conj`).
*
* @private
* @param {Complex128} z - complex number
* @returns {Complex128} conjugate
*/
function conj( z ) {
	return new Complex128( z.re, -z.im );
}

/**
* Returns the squared absolute value of a complex number (`@stdlib/math/base/special/cabs2`).
*
* @private
* @param {Complex128} z - complex number
* @returns {number} squared absolute value
*/
function cabs2( z ) {
	return ( z.re * z.re ) + ( z.im * z.im );
}


// EXPORTS //

export default {
	'mul': cmul,
	'add': cadd,
	'div': cdiv,
	'sub': csub,
	'neg': cneg,
	'abs': cabs,
	'abs2': cabs2,
	'conj': conj,
	'real': real,
	'imag': imag,
	'absAt': cabsAt,
	'abs1At': cabs1At,
	'mulAt': cmulAt,
	'divAt': cdivAt
};
