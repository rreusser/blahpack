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

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dgemmtr from './../lib/strided.js';
import dgemmtrWrapper from './../lib/dgemmtr.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dgemmtr.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});

// Flags of each fixture case (test/fortran/test_dgemmtr.f90):
const CASES = {
	'upper_nn': [ 'upper', 'no-transpose', 'no-transpose' ],
	'upper_nt': [ 'upper', 'no-transpose', 'transpose' ],
	'upper_tn': [ 'upper', 'transpose', 'no-transpose' ],
	'upper_tt': [ 'upper', 'transpose', 'transpose' ],
	'lower_nn': [ 'lower', 'no-transpose', 'no-transpose' ],
	'lower_nt': [ 'lower', 'no-transpose', 'transpose' ],
	'lower_tn': [ 'lower', 'transpose', 'no-transpose' ],
	'lower_tt': [ 'lower', 'transpose', 'transpose' ],
	'upper_nn_k_gt_n': [ 'upper', 'no-transpose', 'no-transpose' ],
	'lower_tt_k_gt_n': [ 'lower', 'transpose', 'transpose' ],
	'upper_nn_beta0': [ 'upper', 'no-transpose', 'no-transpose' ],
	'lower_nt_beta0': [ 'lower', 'no-transpose', 'transpose' ],
	'upper_tn_beta0': [ 'upper', 'transpose', 'no-transpose' ],
	'lower_tt_beta0': [ 'lower', 'transpose', 'transpose' ],
	'upper_nn_beta1': [ 'upper', 'no-transpose', 'no-transpose' ],
	'lower_nt_beta1': [ 'lower', 'no-transpose', 'transpose' ],
	'upper_tn_beta1': [ 'upper', 'transpose', 'no-transpose' ],
	'lower_tt_beta1': [ 'lower', 'transpose', 'transpose' ],
	'lower_nn_alpha1': [ 'lower', 'no-transpose', 'no-transpose' ],
	'upper_alpha0_beta0': [ 'upper', 'no-transpose', 'no-transpose' ],
	'lower_alpha0_beta0': [ 'lower', 'no-transpose', 'no-transpose' ],
	'upper_alpha0_beta1': [ 'upper', 'no-transpose', 'no-transpose' ],
	'upper_alpha0_beta': [ 'upper', 'transpose', 'transpose' ],
	'lower_alpha0_beta': [ 'lower', 'transpose', 'transpose' ],
	'upper_k0': [ 'upper', 'no-transpose', 'no-transpose' ],
	'lower_k0_t': [ 'lower', 'transpose', 'transpose' ],
	'lower_k0_beta0': [ 'lower', 'no-transpose', 'transpose' ],
	'upper_n1': [ 'upper', 'transpose', 'no-transpose' ],
	'lower_n1': [ 'lower', 'no-transpose', 'transpose' ],
	'n0': [ 'upper', 'no-transpose', 'no-transpose' ]
};

const SENTINEL = 999.0;


// FUNCTIONS //

/**
* Look up a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Assert that two floats are within `tol` relative error.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - error message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Returns the shapes (rows, cols) of A and B for given flags.
*
* @private
* @param {string} transa - transpose operation for A
* @param {string} transb - transpose operation for B
* @param {NonNegativeInteger} N - order of C
* @param {NonNegativeInteger} K - inner dimension
* @returns {Object} shapes
*/
function shapes( transa, transb, N, K ) {
	return {
		'ra': ( transa === 'no-transpose' ) ? N : K,
		'ca': ( transa === 'no-transpose' ) ? K : N,
		'rb': ( transb === 'no-transpose' ) ? K : N,
		'cb': ( transb === 'no-transpose' ) ? N : K
	};
}

/**
* Copies a column-major M-by-N matrix into a padded buffer with the given strides and offset.
*
* @private
* @param {Array} src - column-major source (tight leading dimension)
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {integer} s1 - row stride
* @param {integer} s2 - column stride
* @param {NonNegativeInteger} offset - offset
* @param {NonNegativeInteger} len - buffer length
* @returns {Float64Array} buffer (unused slots are NaN)
*/
function embed( src, M, N, s1, s2, offset, len ) {
	const out = new Float64Array( len ).fill( NaN );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out[ offset + ( i * s1 ) + ( j * s2 ) ] = src[ i + ( j * M ) ];
		}
	}
	return out;
}

/**
* Checks C against a fixture: the `uplo` triangle matches, the other triangle still holds the sentinel.
*
* @private
* @param {Float64Array} C - output buffer
* @param {integer} s1 - row stride
* @param {integer} s2 - column stride
* @param {NonNegativeInteger} offset - offset
* @param {Object} tc - fixture case
* @param {string} uplo - triangle
*/
function checkC( C, s1, s2, offset, tc, uplo ) {
	const N = tc.N;
	let inTri;
	let v;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			v = C[ offset + ( i * s1 ) + ( j * s2 ) ];
			inTri = ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
			if ( inTri ) {
				assertClose( v, tc.C[ i + ( j * N ) ], 1e-14, tc.name + ' C(' + i + ',' + j + ')' );
			} else {
				assert.strictEqual( v, SENTINEL, tc.name + ' C(' + i + ',' + j + ') outside the triangle is untouched' );
				assert.strictEqual( tc.C[ i + ( j * N ) ], SENTINEL, tc.name + ' fixture keeps the sentinel' );
			}
		}
	}
}

/**
* Runs a fixture case through the strided API with column-major storage, optionally padded with offsets and leading dimensions larger than tight.
*
* @private
* @param {string} name - case name
* @param {NonNegativeInteger} pad - extra leading-dimension padding
* @param {NonNegativeInteger} off - offset of each array
*/
function runColumnMajor( name, pad, off ) {
	const tc = findCase( name );
	const flags = CASES[ name ];
	const N = tc.N;
	const K = tc.K;
	const s = shapes( flags[ 1 ], flags[ 2 ], N, K );
	const lda = Math.max( 1, s.ra ) + pad;
	const ldb = Math.max( 1, s.rb ) + pad;
	const ldc = Math.max( 1, N ) + pad;
	const A = embed( tc.A, s.ra, s.ca, 1, lda, off, off + ( lda * Math.max( 1, s.ca ) ) );
	const B = embed( tc.B, s.rb, s.cb, 1, ldb, off, off + ( ldb * Math.max( 1, s.cb ) ) );
	const C = embed( tc.C0, N, N, 1, ldc, off, off + ( ldc * Math.max( 1, N ) ) );
	const out = dgemmtr( flags[ 0 ], flags[ 1 ], flags[ 2 ], N, K, tc.alpha, A, 1, lda, off, B, 1, ldb, off, tc.beta, C, 1, ldc, off );
	assert.strictEqual( out, C, 'returns C' );
	checkC( C, 1, ldc, off, tc, flags[ 0 ] );
}


// TESTS //

test( 'dgemmtr: every fixture case (column-major, tight leading dimensions)', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		runColumnMajor( name, 0, 0 );
	});
});

test( 'dgemmtr: every fixture case (padded leading dimensions and offsets; unused slots NaN)', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		runColumnMajor( name, 2, 3 );
	});
});

test( 'dgemmtr: every fixture case (row-major strides)', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const flags = CASES[ name ];
		const N = tc.N;
		const K = tc.K;
		const s = shapes( flags[ 1 ], flags[ 2 ], N, K );
		const lda = Math.max( 1, s.ca );
		const ldb = Math.max( 1, s.cb );
		const ldc = Math.max( 1, N );
		const A = embed( tc.A, s.ra, s.ca, lda, 1, 0, Math.max( 1, s.ra * lda ) );
		const B = embed( tc.B, s.rb, s.cb, ldb, 1, 0, Math.max( 1, s.rb * ldb ) );
		const C = embed( tc.C0, N, N, ldc, 1, 0, Math.max( 1, N * ldc ) );
		dgemmtr( flags[ 0 ], flags[ 1 ], flags[ 2 ], N, K, tc.alpha, A, lda, 1, 0, B, ldb, 1, 0, tc.beta, C, ldc, 1, 0 );
		checkC( C, ldc, 1, 0, tc, flags[ 0 ] );
	});
});

test( 'dgemmtr: negative strides (reversed rows and columns)', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const flags = CASES[ name ];
		const N = tc.N;
		const K = tc.K;
		const s = shapes( flags[ 1 ], flags[ 2 ], N, K );
		if ( N === 0 || K === 0 ) {
			return;
		}

		// Element (i,j) of an M-by-P matrix lives at (M-1-i) + (P-1-j)*M: strides -1 and -M, offset M*P-1.
		const A = embed( tc.A, s.ra, s.ca, -1, -s.ra, ( s.ra * s.ca ) - 1, s.ra * s.ca );
		const B = embed( tc.B, s.rb, s.cb, -1, -s.rb, ( s.rb * s.cb ) - 1, s.rb * s.cb );
		const C = embed( tc.C0, N, N, -1, -N, ( N * N ) - 1, N * N );
		dgemmtr( flags[ 0 ], flags[ 1 ], flags[ 2 ], N, K, tc.alpha, A, -1, -s.ra, ( s.ra * s.ca ) - 1, B, -1, -s.rb, ( s.rb * s.cb ) - 1, tc.beta, C, -1, -N, ( N * N ) - 1 );
		checkC( C, -1, -N, ( N * N ) - 1, tc, flags[ 0 ] );
	});
});

test( 'dgemmtr: layout wrapper (column-major and row-major) matches the fixture', function t() {
	[ 'upper_nn', 'lower_tn', 'upper_nt', 'lower_tt_k_gt_n' ].forEach( function each( name ) {
		const tc = findCase( name );
		const flags = CASES[ name ];
		const N = tc.N;
		const K = tc.K;
		const s = shapes( flags[ 1 ], flags[ 2 ], N, K );
		let A = embed( tc.A, s.ra, s.ca, 1, s.ra, 0, s.ra * s.ca );
		let B = embed( tc.B, s.rb, s.cb, 1, s.rb, 0, s.rb * s.cb );
		let C = embed( tc.C0, N, N, 1, N, 0, N * N );
		dgemmtrWrapper( 'column-major', flags[ 0 ], flags[ 1 ], flags[ 2 ], N, K, tc.alpha, A, s.ra, B, s.rb, tc.beta, C, N );
		checkC( C, 1, N, 0, tc, flags[ 0 ] );

		A = embed( tc.A, s.ra, s.ca, s.ca, 1, 0, s.ra * s.ca );
		B = embed( tc.B, s.rb, s.cb, s.cb, 1, 0, s.rb * s.cb );
		C = embed( tc.C0, N, N, N, 1, 0, N * N );
		dgemmtrWrapper( 'row-major', flags[ 0 ], flags[ 1 ], flags[ 2 ], N, K, tc.alpha, A, s.ca, B, s.cb, tc.beta, C, N );
		checkC( C, N, 1, 0, tc, flags[ 0 ] );
	});
});

test( 'dgemmtr: beta = 0 overwrites NaN in the triangle without reading it; the other triangle is never touched', function t() {
	[ [ 'upper', 'no-transpose', 'no-transpose' ], [ 'lower', 'transpose', 'no-transpose' ], [ 'upper', 'no-transpose', 'transpose' ], [ 'lower', 'transpose', 'transpose' ] ].forEach( function each( f ) {
		const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
		const B = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
		const C = new Float64Array( 4 ).fill( NaN );
		let i;
		let j;
		dgemmtr( f[ 0 ], f[ 1 ], f[ 2 ], 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
		for ( j = 0; j < 2; j++ ) {
			for ( i = 0; i < 2; i++ ) {
				if ( ( f[ 0 ] === 'upper' ) ? ( i <= j ) : ( i >= j ) ) {
					assert.ok( !Number.isNaN( C[ i + ( 2 * j ) ] ), f.join( ',' ) + ': triangle overwritten' );
				} else {
					assert.ok( Number.isNaN( C[ i + ( 2 * j ) ] ), f.join( ',' ) + ': other triangle untouched' );
				}
			}
		}
	});
});

test( 'dgemmtr: alpha = 0 and beta = 0 zero the triangle (NaN in C) and never read A or B', function t() {
	const A = new Float64Array( 4 ).fill( NaN );
	const B = new Float64Array( 4 ).fill( NaN );
	const C = new Float64Array( 4 ).fill( NaN );
	dgemmtr( 'lower', 'no-transpose', 'no-transpose', 2, 2, 0.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	assert.strictEqual( C[ 0 ], 0.0 );
	assert.strictEqual( C[ 1 ], 0.0 );
	assert.ok( Number.isNaN( C[ 2 ] ), 'upper element untouched' );
	assert.strictEqual( C[ 3 ], 0.0 );
});

test( 'dgemmtr: there is no alpha = 0 / beta = 1 quick return, but the result is unchanged', function t() {
	const tc = findCase( 'upper_alpha0_beta1' );
	const C = new Float64Array( tc.C0 );
	dgemmtr( 'upper', 'no-transpose', 'no-transpose', tc.N, tc.K, 0.0, new Float64Array( tc.A ), 1, tc.N, 0, new Float64Array( tc.B ), 1, tc.K, 0, 1.0, C, 1, tc.N, 0 );
	assert.deepStrictEqual( Array.from( C ), tc.C );
});

test( 'dgemmtr: N = 0 returns C unchanged', function t() {
	const C = new Float64Array( [ 5.0 ] );
	const out = dgemmtr( 'upper', 'no-transpose', 'no-transpose', 0, 3, 2.0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, 0.5, C, 1, 1, 0 );
	assert.strictEqual( out, C );
	assert.strictEqual( C[ 0 ], 5.0 );
});

test( 'dgemmtr: strided validates its arguments', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	const C = new Float64Array( 4 );
	assert.throws( function throws() {
		dgemmtr( 'invalid', 'no-transpose', 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	}, TypeError );
	assert.throws( function throws() {
		dgemmtr( 'upper', 'invalid', 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	}, TypeError );
	assert.throws( function throws() {
		dgemmtr( 'upper', 'no-transpose', 'invalid', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	}, TypeError );
	assert.throws( function throws() {
		dgemmtr( 'upper', 'no-transpose', 'no-transpose', -1, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dgemmtr( 'upper', 'no-transpose', 'no-transpose', 2, -1, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
	}, RangeError );
	[ 7, 8, 11, 12, 16, 17 ].forEach( function each( pos ) {
		const args = [ 'upper', 'no-transpose', 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 ];
		args[ pos ] = 0;
		assert.throws( function throws() {
			dgemmtr( ...args );
		}, RangeError, 'zero stride at position ' + pos );
	});
});
