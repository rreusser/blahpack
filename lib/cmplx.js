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
import { real, imag, hypot } from './util.js';


// VARIABLES //

const DIV_SCRATCH = new Float64Array( 2 );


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
* Complex division from parts: out[oo] + out[oo+1]*i = ( ar + ai*i ) / ( br + bi*i ).
*
* THE complex division of this library: every translation of a Fortran complex `/` goes through it (or `cdivAt`, which
* calls it), never through `( ar*br + ai*bi ) / ( br*br + bi*bi )`, which underflows to 0/0 below about 1e-154 and
* overflows above about 1e154 (ticket 0143), and never through stdlib's `cdiv`, a different algorithm that allocates.
*
* This is Smith's method in the operation order gfortran emits for COMPLEX*16 division (GCC's default for Fortran,
* `-fcx-fortran-rules`): it matches gfortran bit for bit, overflow, underflow, signed zeros and ties included, over
* 200,000 random operands spanning the whole exponent range (also `( 1, 0 ) / z`, real `1 / z`). gfortran divides a
* complex by a DOUBLE PRECISION value `d` the same way, as `z / ( d, +0 )`: `cdivTo( out, oo, zr, zi, d, 0.0 )` matches it
* bit for bit, where the componentwise `zr / d`, `zi / d` can differ in the sign of a zero part. LAPACK's ZLADIV and
* DLADIV are a different, more robust algorithm: translate those calls with `zladiv` and `dladiv`.
*
* It allocates nothing: pass a reusable output, e.g. a module-level `const CDIV = new Float64Array( 2 );`. V8 inlines it,
* so it costs the same as writing the formula out at the call site (about 4.5 ns per division on Apple M-series).
* `out` may be the array the operands were read from.
*
* @param {(Float64Array|Array<number>)} out - output array
* @param {NonNegativeInteger} oo - index of the real part of the result in `out`
* @param {number} ar - real part of the numerator
* @param {number} ai - imaginary part of the numerator
* @param {number} br - real part of the denominator
* @param {number} bi - imaginary part of the denominator
* @returns {(Float64Array|Array<number>)} `out`
*/
function cdivTo( out, oo, ar, ai, br, bi ) {
	let r;
	let d;
	if ( Math.abs( bi ) <= Math.abs( br ) ) {
		r = bi / br;
		d = br + ( bi * r );
		out[ oo ] = ( ar + ( ai * r ) ) / d;
		out[ oo + 1 ] = ( ai - ( ar * r ) ) / d;
	} else {
		r = br / bi;
		d = bi + ( br * r );
		out[ oo ] = ( ( ar * r ) + ai ) / d;
		out[ oo + 1 ] = ( ( ai * r ) - ar ) / d;
	}
	return out;
}

/**
* Indexed complex divide: out[oi] = a[ai] / b[bi], by `cdivTo` (see there).
*
* @param {(Float64Array|Array<number>)} out - output array
* @param {NonNegativeInteger} oi - Float64 index for output
* @param {Collection<number>} a - numerator array
* @param {NonNegativeInteger} ai - Float64 index for a
* @param {Collection<number>} b - denominator array
* @param {NonNegativeInteger} bi - Float64 index for b
* @returns {(Float64Array|Array<number>)} `out`
*/
function cdivAt( out, oi, a, ai, b, bi ) {
	return cdivTo( out, oi, a[ ai ], a[ ai + 1 ], b[ bi ], b[ bi + 1 ] );
}

/**
* Divides two complex numbers, as gfortran does (see `cdivTo`). Allocates the result: outside hot loops only.
*
* @param {Complex128} a - numerator
* @param {Complex128} b - denominator
* @returns {Complex128} quotient
*/
function cdiv( a, b ) {
	const q = cdivTo( DIV_SCRATCH, 0, real( a ), imag( a ), real( b ), imag( b ) );
	return new Complex128( q[ 0 ], q[ 1 ] );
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
	'divAt': cdivAt,
	'divTo': cdivTo
};
