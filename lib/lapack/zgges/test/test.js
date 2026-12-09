/* eslint-disable max-len, max-lines-per-function, no-restricted-syntax */


// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgges from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const lines = readFileSync( path.join( fixtureDir, 'zgges.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
		return JSON.parse( line );
	} );


// FUNCTIONS //

/**
* Returns a test case from the fixture data.
*
* @private
* @param {string} name - test case name
* @returns {*} result
*/
function findCase( name ) {
		return fixture.find( function find( t ) { return t.name === name;
	} );
}

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode zlarfg's dznrm2 (through zgeqrf) keeps its own summation order (ticket 0133), so entries
* at rounding level differ from the reference.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance (default mode)
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	assertArrayClose( actual, expected, tol, msg );
}

/**
* Nosel.
*
* @private
* @returns {*} result
*/
function nosel() {
	return false;
}

/**
* Run a zgges test case from fixtures.
*
* @private
* @param {Object} tc - test case from fixture
* @param {string} jobvsl - 'compute-vectors' or 'no-vectors'
* @param {string} jobvsr - 'compute-vectors' or 'no-vectors'
*/
function runCase( tc, jobvsl, jobvsr ) {
	const sdim = new Int32Array( 1 );

	const N = tc.n;
	const tol = 1e-10;

	// Create Complex128Arrays from interleaved re/im data
	const A = new Complex128Array( new Float64Array( tc.Ain ) );
	const B = new Complex128Array( new Float64Array( tc.Bin ) );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VSL = new Complex128Array( N * N );
	const VSR = new Complex128Array( N * N );
	const WORK = new Complex128Array( N + Math.max( 8 * N, 1 ) );
	const RWORK = new Float64Array( ( 2 * N ) + Math.max( 8 * N, 1 ) );
	const BWORK = new Uint8Array( Math.max( 1, N ) );

	const res = zgges( jobvsl, jobvsr, 'none', nosel, N, A, 1, N, 0, B, 1, N, 0, sdim, ALPHA, 1, 0, BETA, 1, 0, VSL, 1, N, 0, VSR, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, BWORK, 1, 0 ); // eslint-disable-line max-len

	assert.equal( res, tc.info, 'info' );
	assert.equal( sdim[ 0 ], tc.sdim, 'sdim' );

	// Check Schur form S (output A)
	assertFixture( toArray( reinterpret( A, 0 ) ), tc.S, tol, 'S' );

	// Check triangular form T (output B)
	assertFixture( toArray( reinterpret( B, 0 ) ), tc.T, tol, 'T' );

	// Check eigenvalue arrays
	assertFixture( toArray( reinterpret( ALPHA, 0 ) ), tc.alpha, tol, 'alpha' );
	assertFixture( toArray( reinterpret( BETA, 0 ) ), tc.beta, tol, 'beta' );

	// Check Schur vectors if computed
	if ( tc.VSL ) {
		assertFixture( toArray( reinterpret( VSL, 0 ) ), tc.VSL, tol, 'VSL' );
	}
	if ( tc.VSR ) {
		assertFixture( toArray( reinterpret( VSR, 0 ) ), tc.VSR, tol, 'VSR' );
	}
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}


// TESTS //

test( 'zgges is a function', function t() {
	assert.equal( typeof zgges, 'function' );
});

test( 'zgges returns info=0 and sdim=0 for N=0', function t() {
	const sdim = new Int32Array( 1 );
	const res = zgges( 'no-vectors', 'no-vectors', 'none', nosel, 0, new Complex128Array( 0 ), 1, 0, 0, new Complex128Array( 0 ), 1, 0, 0, sdim, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, 0, new Complex128Array( 0 ), 1, 0, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Uint8Array( 1 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( res, 0 );
	assert.equal( sdim[ 0 ], 0 );
});

test( 'zgges: 2x2_diag_no_vectors', function t() {
	const tc = findCase( '2x2_diag_no_vectors' );
	runCase( tc, 'no-vectors', 'no-vectors' );
});

test( 'zgges: 2x2_both_vectors', function t() {
	const tc = findCase( '2x2_both_vectors' );
	runCase( tc, 'compute-vectors', 'compute-vectors' );
});

test( 'zgges: 3x3_right_only', function t() {
	const tc = findCase( '3x3_right_only' );
	runCase( tc, 'no-vectors', 'compute-vectors' );
});

test( 'zgges: 3x3_left_only', function t() {
	const tc = findCase( '3x3_left_only' );
	runCase( tc, 'compute-vectors', 'no-vectors' );
});

test( 'zgges: 4x4_complex_both', function t() {
	const tc = findCase( '4x4_complex_both' );
	runCase( tc, 'compute-vectors', 'compute-vectors' );
});

test( 'zgges: 1x1_trivial', function t() {
	const tc = findCase( '1x1_trivial' );
	runCase( tc, 'compute-vectors', 'compute-vectors' );
});

test( 'zgges: 4x4_general', function t() {
	const tc = findCase( '4x4_general' );
	runCase( tc, 'compute-vectors', 'compute-vectors' );
});

test( 'zgges: small matrix triggers A-scaling (ilascl)', function t() {
	const sdim = new Int32Array( 1 );

	const N = 2;
	const A = new Complex128Array( N * N );
	const B = new Complex128Array( N * N );
	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	av[ 0 ] = 1e-160;
	av[ 1 ] = 0.0;
	av[ 2 * ( 1 + N ) ] = 2e-160;
	av[ 2 * ( 1 + N ) + 1 ] = 0.0;
	bv[ 0 ] = 1.0;
	bv[ 2 * ( 1 + N ) ] = 1.0;
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VSL = new Complex128Array( N * N );
	const VSR = new Complex128Array( N * N );
	const WORK = new Complex128Array( N + Math.max( 8 * N, 1 ) );
	const RWORK = new Float64Array( ( 2 * N ) + Math.max( 8 * N, 1 ) );
	const BWORK = new Uint8Array( Math.max( 1, N ) );
	const res = zgges( 'compute-vectors', 'compute-vectors', 'none', nosel, N, A, 1, N, 0, B, 1, N, 0, sdim, ALPHA, 1, 0, BETA, 1, 0, VSL, 1, N, 0, VSR, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, BWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( res, 0, 'info' );
});

test( 'zgges: large matrix triggers B-scaling (ilbscl)', function t() {
	const sdim = new Int32Array( 1 );

	const N = 2;
	const A = new Complex128Array( N * N );
	const B = new Complex128Array( N * N );
	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	av[ 0 ] = 1.0;
	av[ 2 * ( 1 + N ) ] = 2.0;
	bv[ 0 ] = 1e160;
	bv[ 2 * ( 1 + N ) ] = 1e160;
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VSL = new Complex128Array( N * N );
	const VSR = new Complex128Array( N * N );
	const WORK = new Complex128Array( N + Math.max( 8 * N, 1 ) );
	const RWORK = new Float64Array( ( 2 * N ) + Math.max( 8 * N, 1 ) );
	const BWORK = new Uint8Array( Math.max( 1, N ) );
	const res = zgges( 'compute-vectors', 'compute-vectors', 'none', nosel, N, A, 1, N, 0, B, 1, N, 0, sdim, ALPHA, 1, 0, BETA, 1, 0, VSL, 1, N, 0, VSR, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, BWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( res, 0, 'info' );
});

test( 'zgges: sorted eigenvalues with selection function', function t() {
	const sdim = new Int32Array( 1 );

	const N = 3;
	const A = new Complex128Array( N * N );
	const B = new Complex128Array( N * N );
	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	av[ 0 ] = 1.0;
	av[ 1 ] = 1.0;
	av[ 2 * ( 1 + N ) ] = 2.0;
	av[ 2 * ( 1 + N ) + 1 ] = 0.0;
	av[ 2 * ( 2 + 2 * N ) ] = 3.0;
	av[ 2 * ( 2 + 2 * N ) + 1 ] = -1.0;
	bv[ 0 ] = 1.0;
	bv[ 2 * ( 1 + N ) ] = 1.0;
	bv[ 2 * ( 2 + 2 * N ) ] = 1.0;
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VSL = new Complex128Array( N * N );
	const VSR = new Complex128Array( N * N );
	function selctg( alphaRe, alphaIm, betaRe, betaIm ) { // eslint-disable-line no-unused-vars
		if ( betaRe === 0.0 && betaIm === 0.0 ) {
			return false;
		}
		// alpha/beta real part approximation: alphaRe/betaRe (when betaIm ~= 0)
		return alphaRe / betaRe > 1.5;
	}
	const WORK = new Complex128Array( N + Math.max( 8 * N, 1 ) );
	const RWORK = new Float64Array( ( 2 * N ) + Math.max( 8 * N, 1 ) );
	const BWORK = new Uint8Array( Math.max( 1, N ) );
	const res = zgges( 'compute-vectors', 'compute-vectors', 'sort', selctg, N, A, 1, N, 0, B, 1, N, 0, sdim, ALPHA, 1, 0, BETA, 1, 0, VSL, 1, N, 0, VSR, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, BWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( res, 0, 'info' );
	assert.equal( sdim[ 0 ], 2, 'sdim should be 2 (eigenvalues with real part > 1.5)' ); // eslint-disable-line max-len
});
