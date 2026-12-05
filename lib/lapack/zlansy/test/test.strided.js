/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zlansy from './../lib/strided.js';
import base from './../lib/base.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlansy.jsonl' );
const rawLines = readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' );
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s (rel err %s)', msg, expected, actual, relErr ) );
}

/**
* Returns a fixture record by name.
*
* @private
* @param {string} name - case name
* @throws {Error} must be a known fixture
* @returns {Object} fixture record
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}

/**
* Builds a complex matrix in column-major storage from (row, col, re, im) tuples (1-indexed).
*
* @private
* @param {NonNegativeInteger} lda - leading dimension (in complex elements)
* @param {NonNegativeInteger} ncols - number of columns
* @param {Array} cells - flat list of (row, col, re, im) entries
* @returns {Complex128Array} complex storage
*/
function buildA( lda, ncols, cells ) {
	const buf = new Float64Array( 2 * lda * ncols );
	let i, idx;
	for ( i = 0; i < cells.length; i += 4 ) {
		idx = ( ( cells[i] - 1 ) + ( ( cells[i+1] - 1 ) * lda ) ) * 2;
		buf[ idx ] = cells[i+2];
		buf[ idx + 1 ] = cells[i+3];
	}
	return new Complex128Array( buf.buffer );
}


// FIXTURES (matrix data) //

const NMAX = 4;

// 4x4 complex symmetric, upper-stored
const A_UPPER = buildA( NMAX, NMAX, [
	1, 1, 2.0, 1.0,
	1, 2, 1.0, 2.0, 2, 2, 5.0, -1.0,
	1, 3, 3.0, -1.0, 2, 3, 2.0, 1.0, 3, 3, 4.0, 2.0,
	1, 4, 0.5, 0.5, 2, 4, 1.0, -2.0, 3, 4, 3.0, 0.0, 4, 4, 6.0, -3.0
]);

// 4x4 complex symmetric, lower-stored
const A_LOWER = buildA( NMAX, NMAX, [
	1, 1, 2.0, 1.0,
	2, 1, 1.0, 2.0, 2, 2, 5.0, -1.0,
	3, 1, 3.0, -1.0, 3, 2, 2.0, 1.0, 3, 3, 4.0, 2.0,
	4, 1, 0.5, 0.5, 4, 2, 1.0, -2.0, 4, 3, 3.0, 0.0, 4, 4, 6.0, -3.0
]);


// TESTS //

test( 'zlansy: max_upper', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'max_upper' );
	const got = zlansy( 'max', 'upper', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: max_upper' );
});

test( 'zlansy: one_upper', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'one_upper' );
	const got = zlansy( 'one-norm', 'upper', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: one_upper' );
});

test( 'zlansy: inf_upper', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'inf_upper' );
	const got = zlansy( 'inf-norm', 'upper', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: inf_upper' );
});

test( 'zlansy: fro_upper', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'fro_upper' );
	const got = zlansy( 'frobenius', 'upper', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: fro_upper' );
});

test( 'zlansy: one_lower', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'one_lower' );
	const got = zlansy( 'one-norm', 'lower', 4, A_LOWER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: one_lower' );
});

test( 'zlansy: fro_lower', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'fro_lower' );
	const got = zlansy( 'frobenius', 'lower', 4, A_LOWER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: fro_lower' );
});

test( 'zlansy: n0', function t() {
	const WORK = new Float64Array( 4 );
	const tc = findCase( 'n0' );
	const got = zlansy( 'max', 'upper', 0, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	assertClose( got, tc.val, 1e-12, 'zlansy: n0' );
});

test( 'zlansy: max_lower (computed)', function t() {
	const WORK = new Float64Array( 4 );

	// Same matrix data as upper - should yield same max value
	const got = zlansy( 'max', 'lower', 4, A_LOWER, 1, NMAX, 0, WORK, 1, 0 );
	const tc = findCase( 'max_upper' );
	assertClose( got, tc.val, 1e-12, 'zlansy: max_lower' );
});

test( 'zlansy: inf_lower (computed)', function t() {
	const WORK = new Float64Array( 4 );
	const got = zlansy( 'inf-norm', 'lower', 4, A_LOWER, 1, NMAX, 0, WORK, 1, 0 );
	const tc = findCase( 'inf_upper' );
	assertClose( got, tc.val, 1e-12, 'zlansy: inf_lower' );
});

test( 'zlansy: invalid norm returns 0 from base', function t() {
	const WORK = new Float64Array( 4 );

	// The entry points reject an invalid norm; base.js falls through to return 0
	const got = base( 'invalid', 'upper', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	assert.strictEqual( got, 0.0, 'invalid norm returns 0 from base' );
});

test( 'zlansy: throws TypeError for invalid norm, as the layout wrapper does (ticket 0074)', function t() {
	const WORK = new Float64Array( 4 );
	assert.throws( function throws() {
		zlansy( 'invalid', 'upper', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'zlansy: throws TypeError for invalid uplo', function t() {
	const WORK = new Float64Array( 4 );
	assert.throws( function throws() {
		zlansy( 'max', 'invalid', 4, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'zlansy: throws RangeError for negative N', function t() {
	const WORK = new Float64Array( 4 );
	assert.throws( function throws() {
		zlansy( 'max', 'upper', -1, A_UPPER, 1, NMAX, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'zlansy: norms of a matrix scaled by 2^-600 and 2^600 are the unscaled norms times the scale (ticket 0142)', function t() {
	// Every entry has nonzero real and imaginary parts of order one, so squaring a part of the scaled entries underflows (2^-1200) or overflows (2^1200); |a(i,j)| must be computed as a scaled modulus, like Fortran's ABS:
	const SCALES = [ Math.pow( 2.0, -600 ), Math.pow( 2.0, 600 ) ];
	const NORMS = [ 'max', 'one-norm', 'inf-norm', 'frobenius' ];
	const UPLOS = [ 'upper', 'lower' ];
	const N = 4;
	let scaled;
	let ref;
	let got;
	let msg;
	let nm;
	let re;
	let im;
	let si;
	let A;
	let i;
	let j;
	let u;
	let v;

	// symmetric matrix, stored in full (column-major):
	for ( u = 0; u < UPLOS.length; u++ ) {
		v = [];
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				re = 1.5 + Math.min( i, j ) - ( 0.25 * Math.max( i, j ) );
				im = 0.5 + ( 0.125 * Math.min( i, j ) ) + ( 0.375 * Math.max( i, j ) );
				v.push( re, im );
			}
		}
		for ( nm = 0; nm < NORMS.length; nm++ ) {
			A = new Complex128Array( v );
			ref = zlansy( NORMS[ nm ], UPLOS[ u ], N, A, 1, N, 0, new Float64Array( N ), 1, 0 );
			assert.ok( ref > 0.0, 'nonzero norm' );
			for ( si = 0; si < SCALES.length; si++ ) {
				scaled = v.map( function scale( x ) {
					return x * SCALES[ si ];
				});
				A = new Complex128Array( scaled );
				got = zlansy( NORMS[ nm ], UPLOS[ u ], N, A, 1, N, 0, new Float64Array( N ), 1, 0 );
				msg = NORMS[ nm ] + ', ' + UPLOS[ u ] + ', scale 2^' + ( ( si === 0 ) ? '-600' : '600' );
				if ( NORMS[ nm ] === 'frobenius' ) {
					assert.ok( Math.abs( got - ( ref * SCALES[ si ] ) ) <= 1e-15 * ref * SCALES[ si ], msg + ': expected ' + ( ref * SCALES[ si ] ) + ', got ' + got );
				} else {
					assert.strictEqual( got, ref * SCALES[ si ], msg );
				}
			}
		}
	}
});
