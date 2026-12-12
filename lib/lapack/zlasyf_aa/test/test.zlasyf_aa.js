/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlasyfAa from './../lib/zlasyf_aa.js';


// TESTS //

test( 'zlasyfAa is a function', function t() {
	assert.strictEqual( typeof zlasyfAa, 'function', 'is a function' );
});

test( 'zlasyfAa has expected arity', function t() {
	assert.strictEqual( zlasyfAa.length, 12, 'has expected arity' );
});

test( 'zlasyfAa throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zlasyfAa( 'invalid', 'upper', 0, 2, 2, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, new Complex128Array( 4 ), 2, new Complex128Array( 2 ) );
	}, TypeError );
});

test( 'zlasyfAa throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zlasyfAa( 'column-major', 'invalid', 0, 2, 2, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, new Complex128Array( 4 ), 2, new Complex128Array( 2 ) );
	}, TypeError );
});

test( 'zlasyfAa throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		zlasyfAa( 'column-major', 'upper', 0, -1, 2, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, new Complex128Array( 4 ), 2, new Complex128Array( 2 ) );
	}, RangeError );
});

test( 'zlasyfAa throws RangeError for LDA < max(1,M)', function t() {
	assert.throws( function throws() {
		zlasyfAa( 'column-major', 'upper', 0, 4, 2, new Complex128Array( 16 ), 2, new Int32Array( 4 ), 1, new Complex128Array( 16 ), 4, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'zlasyfAa throws RangeError for LDH < max(1,M)', function t() {
	assert.throws( function throws() {
		zlasyfAa( 'column-major', 'upper', 0, 4, 2, new Complex128Array( 16 ), 4, new Int32Array( 4 ), 1, new Complex128Array( 16 ), 2, new Complex128Array( 4 ) );
	}, RangeError );
});

test( 'zlasyfAa accepts row-major', function t() {
	const info = zlasyfAa( 'row-major', 'lower', 0, 2, 2, new Complex128Array( 4 ), 2, new Int32Array( 2 ), 1, new Complex128Array( 4 ), 2, new Complex128Array( 2 ) );
	assert.ok( info instanceof Complex128Array );
});

test( 'zlasyfAa: leading-dimension bounds follow the array extents (ticket 0087)', function t() {
	// H is M by NB (ZLASYF_AA: LDH >= max(1,M)).
	function Z() {
		return new Complex128Array( 1024 );
	}
	function I() {
		return new Int32Array( 1024 );
	}
	function call( order, ld ) {
		const L = { 'LDA': 16, 'LDH': 16 };
		Object.assign( L, ld );
		return zlasyfAa( order, 'upper', 0, 6, 2, Z(), L.LDA, I(), 1, Z(), L.LDH, Z() );
	}
	assert.doesNotThrow( function ok() {
		call( 'column-major', { 'LDH': 6 } );
	}, 'column-major LDH = 6 is accepted' );
	assert.throws( function bad() {
		call( 'column-major', { 'LDH': 5 } );
	}, RangeError, 'column-major LDH = 5 is rejected' );
	assert.doesNotThrow( function ok() {
		call( 'row-major', { 'LDH': 2 } );
	}, 'row-major LDH = 2 is accepted' );
	assert.throws( function bad() {
		call( 'row-major', { 'LDH': 1 } );
	}, RangeError, 'row-major LDH = 1 is rejected' );
});
