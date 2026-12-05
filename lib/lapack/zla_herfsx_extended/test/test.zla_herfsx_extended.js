/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlaHerfsxExtended from './../lib/zla_herfsx_extended.js';


// FUNCTIONS //

/**
* Invokes the layout wrapper with the supplied `order`, `uplo`, and `N`.
*
* @private
* @param {string} order - storage layout
* @param {string} uplo - matrix triangle
* @param {integer} N - order of `A`
* @returns {Function} thunk suitable for `assert.throws`
*/
function call( order, uplo, N ) {
	return function thunk() {
		const nrhs = 1;
		const A = new Complex128Array( 4 );
		const AF = new Complex128Array( 4 );
		const IPIV = new Int32Array( 2 );
		const c = new Float64Array( 2 );
		const B = new Complex128Array( 2 );
		const Y = new Complex128Array( 2 );
		const BERR = new Float64Array( 1 );
		const EBN = new Float64Array( 3 );
		const EBC = new Float64Array( 3 );
		const RES = new Complex128Array( 2 );
		const AYB = new Float64Array( 2 );
		const DY = new Complex128Array( 2 );
		const YT = new Complex128Array( 2 );
		zlaHerfsxExtended( order, 1, uplo, N, nrhs, A, 2, AF, 2, IPIV, 1, false, c, 1, B, 2, Y, 2, BERR, 1, 2, EBN, 1, EBC, 1, RES, 1, AYB, 1, DY, 1, YT, 1, 1e-10, 10, 0.5, 0.25, false );
	};
}


// TESTS //

test( 'zlaHerfsxExtended is a function', function t() {
	assert.strictEqual( typeof zlaHerfsxExtended, 'function', 'is a function' );
});

test( 'zlaHerfsxExtended has expected arity', function t() {
	assert.strictEqual( zlaHerfsxExtended.length, 38, 'has expected arity' );
});

test( 'throws TypeError for invalid order', function t() {
	assert.throws( call( 'invalid', 'upper', 2 ), TypeError );
});

test( 'throws TypeError for invalid uplo', function t() {
	assert.throws( call( 'row-major', 'invalid', 2 ), TypeError );
});

test( 'throws RangeError for negative N', function t() {
	assert.throws( call( 'row-major', 'upper', -1 ), RangeError );
});
