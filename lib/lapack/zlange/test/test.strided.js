/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import zlange from './../lib/strided.js';


// FIXTURES //

const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlange.jsonl' );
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
* Builds a complex column-major matrix from (row, col, re, im) tuples (1-indexed).
*
* @private
* @param {NonNegativeInteger} lda - leading dimension (in complex elements)
* @param {NonNegativeInteger} ncols - number of columns
* @param {Array} cells - flat list of (row, col, re, im) entries
* @returns {Complex128Array} packed storage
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

const LDA = 4;

// 2x2 complex matrix
const A_2X2 = buildA( LDA, 4, [
	1, 1, 1.0, 2.0, 2, 1, 3.0, 4.0,
	1, 2, 5.0, 6.0, 2, 2, 7.0, 8.0
]);

// 1x1 complex matrix
const A_1X1 = buildA( LDA, 1, [ 1, 1, 3.0, 4.0 ] );


// FUNCTIONS //

/**
* Runs a single norm-check fixture.
*
* @private
* @param {string} name - fixture name
* @param {string} norm - norm type
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - cols
* @param {Complex128Array} A - storage
*/
function runCase( name, norm, M, N, A ) {
	const WORK = new Float64Array( Math.max( M, 1 ) );
	const tc = findCase( name );
	const got = zlange( norm, M, N, A, 1, LDA, 0, WORK, 1, 0 );
	assertClose( got, tc.result, 1e-12, 'zlange: ' + name );
}


// TESTS //

test( 'zlange: zlange_max', function t() {
	runCase( 'zlange_max', 'max', 2, 2, A_2X2 );
});

test( 'zlange: zlange_one', function t() {
	runCase( 'zlange_one', 'one-norm', 2, 2, A_2X2 );
});

test( 'zlange: zlange_inf', function t() {
	runCase( 'zlange_inf', 'inf-norm', 2, 2, A_2X2 );
});

test( 'zlange: zlange_frob', function t() {
	runCase( 'zlange_frob', 'frobenius', 2, 2, A_2X2 );
});

test( 'zlange: zlange_m_zero', function t() {
	runCase( 'zlange_m_zero', 'max', 0, 2, A_2X2 );
});

test( 'zlange: zlange_n_zero', function t() {
	runCase( 'zlange_n_zero', 'max', 2, 0, A_2X2 );
});

test( 'zlange: zlange_1x1', function t() {
	runCase( 'zlange_1x1', 'frobenius', 1, 1, A_1X1 );
});

test( 'zlange: 1x1 max norm', function t() {
	const WORK = new Float64Array( 1 );

	// |3+4i| = 5
	const got = zlange( 'max', 1, 1, A_1X1, 1, LDA, 0, WORK, 1, 0 );
	assertClose( got, 5.0, 1e-12, 'zlange: 1x1 max' );
});

test( 'zlange: 1x1 one-norm', function t() {
	const WORK = new Float64Array( 1 );
	const got = zlange( 'one-norm', 1, 1, A_1X1, 1, LDA, 0, WORK, 1, 0 );
	assertClose( got, 5.0, 1e-12, 'zlange: 1x1 one' );
});

test( 'zlange: 1x1 inf-norm', function t() {
	const WORK = new Float64Array( 1 );
	const got = zlange( 'inf-norm', 1, 1, A_1X1, 1, LDA, 0, WORK, 1, 0 );
	assertClose( got, 5.0, 1e-12, 'zlange: 1x1 inf' );
});

test( 'zlange: throws TypeError for invalid norm', function t() {
	const WORK = new Float64Array( 4 );
	assert.throws( function throws() {
		zlange( 'invalid', 2, 2, A_2X2, 1, LDA, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'zlange: throws RangeError for negative M', function t() {
	const WORK = new Float64Array( 4 );
	assert.throws( function throws() {
		zlange( 'max', -1, 2, A_2X2, 1, LDA, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'zlange: throws RangeError for negative N', function t() {
	const WORK = new Float64Array( 4 );
	assert.throws( function throws() {
		zlange( 'max', 2, -1, A_2X2, 1, LDA, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'zlange: NaN entries propagate to the max, one, and inf norms (reference uses DISNAN)', function t() {
	// 2x2 column-major: [ 10, NaN; 1+i, 2 ]; the NaN is encountered after a larger finite value.
	const A = new Complex128Array( [ 10.0, 0.0, 1.0, 1.0, NaN, 0.0, 2.0, 0.0 ] );
	const WORK = new Float64Array( 2 );

	assert.ok( Number.isNaN( zlange( 'max', 2, 2, A, 1, 2, 0, WORK, 1, 0 ) ), 'max' );
	assert.ok( Number.isNaN( zlange( 'one-norm', 2, 2, A, 1, 2, 0, WORK, 1, 0 ) ), 'one-norm' );
	assert.ok( Number.isNaN( zlange( 'inf-norm', 2, 2, A, 1, 2, 0, WORK, 1, 0 ) ), 'inf-norm' );
	assert.ok( Number.isNaN( WORK[ 0 ] ), 'inf-norm row sum of row 1' );
	assert.equal( WORK[ 1 ], Math.SQRT2 + 2.0, 'inf-norm row sum of row 2' );
});


// COMPLEX MODULUS (ticket 0146) //

// Every stored entry is z0 = 2.6925073999222928e+57 + 1.6816266569090004e+57i. The reference's ABS of a COMPLEX*16 (libm hypot) gives |z0| = 0x4BE02EEB2FBD5E1C, one ulp below the scaled form mx*sqrt(1+(mn/mx)^2); each norm must match the Fortran bit for bit.
const MOD_NORMS = {
	'M': 'max',
	'1': 'one-norm',
	'I': 'inf-norm'
};

/**
* Returns a complex array whose every element is z0.
*
* @private
* @param {NonNegativeInteger} n - number of elements
* @returns {Complex128Array} array
*/
function modulusFilled( n ) {
	const view = new Float64Array( 2 * n );
	let i;
	for ( i = 0; i < n; i++ ) {
		view[ 2 * i ] = 2.6925073999222928e+57;
		view[ ( 2 * i ) + 1 ] = 1.6816266569090004e+57;
	}
	return new Complex128Array( view.buffer );
}

test( 'zlange: COMPLEX MODULUS (ticket 0146): each norm matches the reference bit for bit', function t() {
	let name, k;
	for ( k in MOD_NORMS ) {
		if ( Object.hasOwn( MOD_NORMS, k ) ) {
			name = 'modulus_' + k;
			assert.ok( Object.is( zlange( MOD_NORMS[ k ], 2, 2, modulusFilled( 4 ), 1, 2, 0, new Float64Array( 4 ), 1, 0 ), findCase( name ).result ), name );
		}
	}
});
