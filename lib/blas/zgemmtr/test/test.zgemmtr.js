/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgemmtr from './../lib/zgemmtr.js';


// FIXTURES //

const fixtureURL = new URL( '../../../../test/fixtures/zgemmtr.jsonl', import.meta.url );
const byName = {};
readFileSync( fixtureURL, 'utf8' ).trim().split( '\n' ).forEach( function parse( line ) {
	const c = JSON.parse( line );
	byName[ c.name ] = c;
});


// VARIABLES //

const ALPHA = new Complex128( 0.5, -1.5 );
const BETA = new Complex128( 0.3, -0.7 );


// FUNCTIONS //

/**
* Returns a new array of `n` complex zeros.
*
* @private
* @param {NonNegativeInteger} n - length
* @returns {Complex128Array} array
*/
function z( n ) {
	return new Complex128Array( n );
}

/**
* Converts a column-major packed m-by-n matrix to storage with leading dimension `ld`.
*
* @private
* @param {Array<number>} packed - column-major interleaved values
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {string} order - layout
* @param {PositiveInteger} ld - leading dimension
* @returns {Complex128Array} storage
*/
function store( packed, m, n, order, ld ) {
	const X = new Complex128Array( ld * Math.max( m, n ) );
	const v = reinterpret( X, 0 );
	let p;
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			p = ( order === 'column-major' ) ? 2 * ( i + ( j * ld ) ) : 2 * ( ( i * ld ) + j );
			v[ p ] = packed[ 2 * ( i + ( j * m ) ) ];
			v[ p + 1 ] = packed[ ( 2 * ( i + ( j * m ) ) ) + 1 ];
		}
	}
	return X;
}

/**
* Runs a fixture case through the layout wrapper and checks C.
*
* @private
* @param {string} order - layout
* @param {string} name - case name
* @param {Array} args - `[ uplo, transa, transb, N, K ]`
*/
function check( order, name, args ) {
	const tc = byName[ name ];
	const N = args[ 3 ];
	const K = args[ 4 ];
	const ra = ( args[ 1 ] === 'no-transpose' ) ? N : K;
	const ca = ( args[ 1 ] === 'no-transpose' ) ? K : N;
	const rb = ( args[ 2 ] === 'no-transpose' ) ? K : N;
	const cb = ( args[ 2 ] === 'no-transpose' ) ? N : K;
	const lda = ( ( order === 'column-major' ) ? ra : ca ) + 1;
	const ldb = ( ( order === 'column-major' ) ? rb : cb ) + 1;
	const ldc = N + 1;
	const A = store( tc.A, ra, ca, order, lda );
	const B = store( tc.B, rb, cb, order, ldb );
	const C = store( tc.C0, N, N, order, ldc );
	const expected = store( tc.C, N, N, order, ldc );
	const out = zgemmtr( order, args[ 0 ], args[ 1 ], args[ 2 ], N, K, ALPHA, A, lda, B, ldb, BETA, C, ldc );
	const actual = reinterpret( out, 0 );
	const want = reinterpret( expected, 0 );
	let err;
	let i;
	assert.strictEqual( out, C, 'returns C' );
	for ( i = 0; i < want.length; i++ ) {
		err = Math.abs( actual[ i ] - want[ i ] ) / ( ( want[ i ] === 0.0 ) ? 1.0 : Math.abs( want[ i ] ) );
		assert.ok( err <= 1e-14, name + ' ' + order + '[' + i + ']: expected ' + want[ i ] + ', got ' + actual[ i ] );
	}
}


// TESTS //

test( 'zgemmtr is a function', function t() {
	assert.strictEqual( typeof zgemmtr, 'function', 'is a function' );
});

test( 'zgemmtr has expected arity', function t() {
	assert.strictEqual( zgemmtr.length, 14, 'has expected arity' );
});

test( 'zgemmtr matches the fixture in both layouts', function t() {
	[ 'column-major', 'row-major' ].forEach( function each( order ) {
		check( order, 'U_NN_beta3', [ 'upper', 'no-transpose', 'no-transpose', 3, 2 ] );
		check( order, 'L_NT_beta3', [ 'lower', 'no-transpose', 'transpose', 3, 2 ] );
		check( order, 'U_CN_beta3', [ 'upper', 'conjugate-transpose', 'no-transpose', 3, 2 ] );
		check( order, 'L_TC_beta3', [ 'lower', 'transpose', 'conjugate-transpose', 3, 2 ] );
		check( order, 'U_CT_k_gt_n', [ 'upper', 'conjugate-transpose', 'transpose', 2, 4 ] );
		check( order, 'L_NC_k_gt_n', [ 'lower', 'no-transpose', 'conjugate-transpose', 2, 4 ] );
	});
});

test( 'zgemmtr throws TypeError for an invalid order', function t() {
	assert.throws( function throws() {
		zgemmtr( 'invalid', 'upper', 'no-transpose', 'no-transpose', 2, 2, ALPHA, z( 4 ), 2, z( 4 ), 2, BETA, z( 4 ), 2 );
	}, TypeError );
});

test( 'zgemmtr throws TypeError for an invalid uplo', function t() {
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'invalid', 'no-transpose', 'no-transpose', 2, 2, ALPHA, z( 4 ), 2, z( 4 ), 2, BETA, z( 4 ), 2 );
	}, TypeError );
});

test( 'zgemmtr throws TypeError for an invalid transa', function t() {
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'invalid', 'no-transpose', 2, 2, ALPHA, z( 4 ), 2, z( 4 ), 2, BETA, z( 4 ), 2 );
	}, TypeError );
});

test( 'zgemmtr throws TypeError for an invalid transb', function t() {
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'no-transpose', 'invalid', 2, 2, ALPHA, z( 4 ), 2, z( 4 ), 2, BETA, z( 4 ), 2 );
	}, TypeError );
});

test( 'zgemmtr throws RangeError for a negative N', function t() {
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'no-transpose', 'no-transpose', -1, 2, ALPHA, z( 4 ), 2, z( 4 ), 2, BETA, z( 4 ), 2 );
	}, RangeError );
});

test( 'zgemmtr throws RangeError for a negative K', function t() {
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'no-transpose', 'no-transpose', 2, -1, ALPHA, z( 4 ), 2, z( 4 ), 2, BETA, z( 4 ), 2 );
	}, RangeError );
});

test( 'zgemmtr throws RangeError for a too-small LDA', function t() {
	// Column-major: LDA >= max(1, N) when transa = 'no-transpose', else max(1, K):
	assert.throws( function throws() {
		zgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 3, 2, ALPHA, z( 12 ), 2, z( 12 ), 3, BETA, z( 12 ), 3 );
	}, RangeError );
	assert.throws( function throws() {
		zgemmtr( 'column-major', 'upper', 'transpose', 'no-transpose', 2, 3, ALPHA, z( 12 ), 2, z( 12 ), 3, BETA, z( 12 ), 2 );
	}, RangeError );

	// Row-major: LDA >= max(1, K) when transa = 'no-transpose', else max(1, N):
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'no-transpose', 'no-transpose', 2, 3, ALPHA, z( 12 ), 2, z( 12 ), 2, BETA, z( 12 ), 2 );
	}, RangeError );
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'transpose', 'no-transpose', 3, 2, ALPHA, z( 12 ), 2, z( 12 ), 3, BETA, z( 12 ), 3 );
	}, RangeError );
});

test( 'zgemmtr throws RangeError for a too-small LDB', function t() {
	// Column-major: LDB >= max(1, K) when transb = 'no-transpose', else max(1, N):
	assert.throws( function throws() {
		zgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 2, 3, ALPHA, z( 12 ), 2, z( 12 ), 2, BETA, z( 12 ), 2 );
	}, RangeError );
	assert.throws( function throws() {
		zgemmtr( 'column-major', 'upper', 'no-transpose', 'transpose', 3, 2, ALPHA, z( 12 ), 3, z( 12 ), 2, BETA, z( 12 ), 3 );
	}, RangeError );

	// Row-major: LDB >= max(1, N) when transb = 'no-transpose', else max(1, K):
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'no-transpose', 'no-transpose', 3, 2, ALPHA, z( 12 ), 2, z( 12 ), 2, BETA, z( 12 ), 3 );
	}, RangeError );
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'upper', 'no-transpose', 'transpose', 2, 3, ALPHA, z( 12 ), 3, z( 12 ), 2, BETA, z( 12 ), 2 );
	}, RangeError );
});

test( 'zgemmtr throws RangeError for a too-small LDC', function t() {
	assert.throws( function throws() {
		zgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 3, 2, ALPHA, z( 12 ), 3, z( 12 ), 2, BETA, z( 12 ), 2 );
	}, RangeError );
	assert.throws( function throws() {
		zgemmtr( 'row-major', 'lower', 'no-transpose', 'no-transpose', 3, 2, ALPHA, z( 12 ), 2, z( 12 ), 3, BETA, z( 12 ), 2 );
	}, RangeError );
});
