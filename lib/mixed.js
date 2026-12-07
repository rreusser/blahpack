/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Mixed real/complex arithmetic, componentwise: the default (ticket 0152).
*
* A real times a complex value is `( r*xr, r*xi )` and a complex value divided by a real one is `( xr/d, xi/d )`.
* With finite operands every nonzero result has the same bits as the reference, where gfortran evaluates the full
* complex operation with `( r, +0 )` (lib/mixed-exact.js): the two differ only in the sign of a zero part, and in giving
* Inf where gfortran gives NaN. In a rotation loop the componentwise form is 6 to 27% faster (ticket 0155).
*
* Translations import this file; the reference-exact mode loads lib/mixed-exact.js in its place: `node --import
* ./bin/exact-mode.mjs` (`npm run test:exact`); the published bundles are componentwise (ticket 0155). Both files export
* the same functions; every call site is a reference mixed operation (data/fortran-mixed-arith.json). See
* docs/optimization-policy.md, "Three verification tiers".
*/

/**
* Real part of `r * ( xr + xi*i )` for a real `r`.
*
* @param {number} r - real factor
* @param {number} xr - real part of the complex factor
* @param {number} xi - imaginary part of the complex factor (unused; the exact form reads it)
* @returns {number} real part of the product
*/
function rmulRe( r, xr, xi ) { // eslint-disable-line no-unused-vars
	return xr * r;
}

/**
* Imaginary part of `r * ( xr + xi*i )` for a real `r`.
*
* @param {number} r - real factor
* @param {number} xr - real part of the complex factor (unused; the exact form reads it)
* @param {number} xi - imaginary part of the complex factor
* @returns {number} imaginary part of the product
*/
function rmulIm( r, xr, xi ) {
	return xi * r;
}

/**
* Real part of `( xr + xi*i ) / d` for a real `d`.
*
* @param {number} xr - real part of the numerator
* @param {number} xi - imaginary part of the numerator (unused; the exact form reads it)
* @param {number} d - real denominator
* @returns {number} real part of the quotient
*/
function rdivRe( xr, xi, d ) { // eslint-disable-line no-unused-vars
	return xr / d;
}

/**
* Imaginary part of `( xr + xi*i ) / d` for a real `d`.
*
* @param {number} xr - real part of the numerator (unused; the exact form reads it)
* @param {number} xi - imaginary part of the numerator
* @param {number} d - real denominator
* @returns {number} imaginary part of the quotient
*/
function rdivIm( xr, xi, d ) {
	return xi / d;
}


// EXPORTS //

export default {
	'exact': false,
	'rmulRe': rmulRe,
	'rmulIm': rmulIm,
	'rdivRe': rdivRe,
	'rdivIm': rdivIm
};
