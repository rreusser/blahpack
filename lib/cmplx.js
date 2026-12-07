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
import { real, imag, hypot, fmaSquare } from './util.js';


// VARIABLES //

const DIV_SCRATCH = new Float64Array( 2 );

// `csqrtTo` computes unscaled when the larger part's magnitude lies in [2^-300, 2^500].
const SQRT_SMALL = 4.909093465297727e-91;
const SQRT_BIG = 3.273390607896142e+150;

// Exact rescaling factors `csqrtTo` applies outside that range (2^600 and 2^-600), and their square roots.
const SQRT_UP = 4.149515568880993e+180;
const SQRT_DOWN = 2.409919865102884e-181;
const SQRT_UP_ROOT = 2.037035976334486e+90;
const SQRT_DOWN_ROOT = 4.909093465297727e-91;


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
* Stores `sqrt( re + im*i )` given `t`, the root's larger part: `( t, ±|im| / ( 2t ) )` when the sign bit of `re`
* is clear, `( |im| / ( 2t ), ±t )` when it is set, the sign following the sign bit of `im` (see `csqrtTo`).
*
* @private
* @param {(Float64Array|Array<number>)} out - output array
* @param {NonNegativeInteger} oo - index of the real part of the result in `out`
* @param {number} re - real part of the operand
* @param {number} im - imaginary part of the operand
* @param {number} t - `sqrt( ( |re| + |re + im*i| ) / 2 )`
* @returns {(Float64Array|Array<number>)} `out`
*/
function csqrtStore( out, oo, re, im, t ) {
	const o = Math.abs( im ) / ( 2.0 * t );
	const negIm = ( im < 0.0 || ( im === 0.0 && 1.0 / im < 0.0 ) );
	if ( re > 0.0 || ( re === 0.0 && 1.0 / re > 0.0 ) ) {
		out[ oo ] = t;
		out[ oo + 1 ] = ( negIm ) ? -o : o;
	} else {
		out[ oo ] = o;
		out[ oo + 1 ] = ( negIm ) ? -t : t;
	}
	return out;
}

/**
* The rare cases of `csqrtTo`, kept out of its hot path: the C99 Annex G special values as libm's `csqrt` returns
* them, zero, and operands with a part outside `[2^-300, 2^500]` in magnitude, rescaled exactly by `2^±600`.
*
* @private
* @param {(Float64Array|Array<number>)} out - output array
* @param {NonNegativeInteger} oo - index of the real part of the result in `out`
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {(Float64Array|Array<number>)} `out`
*/
function csqrtSpecial( out, oo, re, im ) {
	const ax = Math.abs( re );
	const ay = Math.abs( im );
	const negIm = ( im < 0.0 || ( im === 0.0 && 1.0 / im < 0.0 ) );
	if ( ay === Infinity ) {
		out[ oo ] = Infinity;
		out[ oo + 1 ] = im;
		return out;
	}
	if ( re !== re ) {
		out[ oo ] = NaN;
		out[ oo + 1 ] = NaN;
		return out;
	}
	if ( ax === Infinity ) {
		if ( re > 0.0 ) {
			out[ oo ] = Infinity;
			out[ oo + 1 ] = ( im === im ) ? ( ( negIm ) ? -0.0 : 0.0 ) : im;
		} else {
			out[ oo ] = ( im === im ) ? 0.0 : NaN;
			out[ oo + 1 ] = ( negIm ) ? -Infinity : Infinity;
		}
		return out;
	}
	if ( im !== im ) {
		out[ oo ] = NaN;
		out[ oo + 1 ] = NaN;
		return out;
	}
	if ( ax === 0.0 && ay === 0.0 ) {
		out[ oo ] = 0.0;
		out[ oo + 1 ] = im;
		return out;
	}
	let k = SQRT_UP;
	let kr = SQRT_DOWN_ROOT;
	if ( Math.max( ax, ay ) > SQRT_BIG ) {
		k = SQRT_DOWN;
		kr = SQRT_UP_ROOT;
	}
	const xs = re * k;
	const ys = im * k;
	return csqrtStore( out, oo, re, im, Math.sqrt( ( Math.abs( xs ) + Math.sqrt( fmaSquare( xs, ys * ys ) ) ) * 0.5 ) * kr );
}

/**
* Complex square root from parts: out[oo] + out[oo+1]*i = sqrt( re + im*i ), the principal branch.
*
* THE complex square root of this library: every translation of a Fortran `SQRT` of a COMPLEX*16 value goes through it,
* never through a local copy (ticket 0149). It matches gfortran's runtime `SQRT` (libm `csqrt` on macOS, where the
* reference fixtures are generated) bit for bit over three million random operands spanning the whole exponent range,
* near-ties and the C99 special values (`lib/cmplx.test.js`). With `t = sqrt( ( |re| + sqrt( fma( re, re, im*im ) ) ) / 2 )`
* the result is `( t, im / ( 2t ) )` when the sign bit of `re` is clear (so for `re = +0`) and `( |im| / ( 2t ), ±t )`
* when it is set (so for `re = -0`), the sign of the imaginary part following the sign bit of `im`: `sqrt( (-4, -0) )`
* is `(0, -2)`. The fused multiply-add squares the real part, not the larger one, unlike `hypot`; it is emulated
* (`fmaSquare` in `lib/util.js`). Parts outside `[2^-300, 2^500]` in magnitude are rescaled exactly by `2^±600`. The rare cases (special values,
* rescaling) live in `csqrtSpecial`, so this hot path stays small enough for V8 to inline: 26 ns a call before the
* split, 12 after, with bit-identical results.
*
* It allocates nothing: pass a reusable output, e.g. a module-level `const CSQRT = new Float64Array( 2 );`.
*
* @param {(Float64Array|Array<number>)} out - output array
* @param {NonNegativeInteger} oo - index of the real part of the result in `out`
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {(Float64Array|Array<number>)} `out`
*/
function csqrtTo( out, oo, re, im ) {
	const ax = Math.abs( re );
	const m = Math.max( ax, Math.abs( im ) );
	if ( !( m >= SQRT_SMALL && m <= SQRT_BIG ) ) {
		return csqrtSpecial( out, oo, re, im );
	}
	return csqrtStore( out, oo, re, im, Math.sqrt( ( ax + Math.sqrt( fmaSquare( re, im * im ) ) ) * 0.5 ) );
}

/**
* Real part of `r * ( xr + xi*i )` for a real `r`, as gfortran evaluates a DOUBLE PRECISION times a COMPLEX*16 value
* (either order): a full complex multiply by `( r, +0 )`, `xr*r - xi*0`. Componentwise `xr*r` differs in the sign of a
* zero (ticket 0152). V8 inlines it.
*
* @param {number} r - real factor
* @param {number} xr - real part of the complex factor
* @param {number} xi - imaginary part of the complex factor
* @returns {number} real part of the product
*/
function rmulRe( r, xr, xi ) {
	return ( xr * r ) - ( xi * 0.0 );
}

/**
* Imaginary part of `r * ( xr + xi*i )` for a real `r`, as gfortran evaluates it: `xr*0 + xi*r` (see `rmulRe`).
*
* @param {number} r - real factor
* @param {number} xr - real part of the complex factor
* @param {number} xi - imaginary part of the complex factor
* @returns {number} imaginary part of the product
*/
function rmulIm( r, xr, xi ) {
	return ( xr * 0.0 ) + ( xi * r );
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
	'divTo': cdivTo,
	'sqrtTo': csqrtTo,
	'rmulRe': rmulRe,
	'rmulIm': rmulIm
};
