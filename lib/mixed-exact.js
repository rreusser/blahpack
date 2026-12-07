/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Mixed real/complex arithmetic, reference-exact (ticket 0152).
*
* gfortran converts the real operand of a COMPLEX*16 operation to `( r, +0 )` and evaluates the full complex
* operation. These functions do the same, so results match the reference bit for bit: the sign of a zero part, and NaN
* where an operand is infinite (`( Inf, 1 )*2` has imaginary part `Inf*0 + 1*2`, NaN).
*
* Translations import lib/mixed.js, the componentwise default. The reference-exact mode loads this file in its place:
* `node --import ./bin/exact-mode.mjs` (`npm run test:exact`); the published bundles are componentwise (ticket 0155).
* Both files export the same functions. See docs/optimization-policy.md, "Three verification tiers".
*/

/**
* Real part of `r * ( xr + xi*i )` for a real `r`, as gfortran evaluates a DOUBLE PRECISION times a COMPLEX*16 value
* (either order): `xr*r - xi*0`.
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
* Imaginary part of `r * ( xr + xi*i )` for a real `r`, as gfortran evaluates it: `xr*0 + xi*r`.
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
* Real part of `( xr + xi*i ) / d` for a real `d`, as gfortran evaluates a COMPLEX*16 divided by a DOUBLE PRECISION
* value: Smith's division by `( d, +0 )`, bit for bit `cmplx.divTo( out, oo, xr, xi, d, 0.0 )`.
*
* @param {number} xr - real part of the numerator
* @param {number} xi - imaginary part of the numerator
* @param {number} d - real denominator
* @returns {number} real part of the quotient
*/
function rdivRe( xr, xi, d ) {
	const r = 0.0 / d;
	return ( xr + ( xi * r ) ) / ( d + ( 0.0 * r ) );
}

/**
* Imaginary part of `( xr + xi*i ) / d` for a real `d`, as gfortran evaluates it (see `rdivRe`).
*
* @param {number} xr - real part of the numerator
* @param {number} xi - imaginary part of the numerator
* @param {number} d - real denominator
* @returns {number} imaginary part of the quotient
*/
function rdivIm( xr, xi, d ) {
	const r = 0.0 / d;
	return ( xi - ( xr * r ) ) / ( d + ( 0.0 * r ) );
}


// EXPORTS //

export default {
	'exact': true,
	'rmulRe': rmulRe,
	'rmulIm': rmulIm,
	'rdivRe': rdivRe,
	'rdivIm': rdivIm
};
