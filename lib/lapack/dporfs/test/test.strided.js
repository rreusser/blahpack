/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpotrf from '../../dpotrf/lib/base.js';
import dpotrs from '../../dpotrs/lib/base.js';
import dporfs from './../lib/strided.js';

// FIXTURES //

import basic_upper_3x3 from './fixtures/basic_upper_3x3.json' with { type: 'json' };
import basic_lower_3x3 from './fixtures/basic_lower_3x3.json' with { type: 'json' };
import multi_rhs_3x3 from './fixtures/multi_rhs_3x3.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import illcond_5x5 from './fixtures/illcond_5x5.json' with { type: 'json' };
import safe1_upper from './fixtures/safe1_upper.json' with { type: 'json' };
import safe1_lower from './fixtures/safe1_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	if ( expected === 0.0 ) {
		assert.ok( Math.abs( actual ) <= tol, msg + ': expected ~0, got ' + actual );
		return;
	}
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Sets up a system: factorizes A with dpotrf, solves with dpotrs, returns all arrays.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {Array} aVals - column-major values for A (N*N)
* @param {Array} bVals - column-major values for B (N*NRHS)
* @param {number} N - matrix order
* @param {number} nrhs - number of right-hand sides
* @returns {Object} { A, AF, B, X, FERR, BERR }
*/
function setupSystem( uplo, aVals, bVals, N, nrhs ) {
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	let info;
	const AF = new Float64Array( aVals );
	const A = new Float64Array( aVals );
	const B = new Float64Array( bVals );
	const X = new Float64Array( bVals );

	// Factorize AF = U^T*U or L*L^T
	info = dpotrf( uplo, N, AF, 1, N, 0 );
	assert.equal( info, 0, 'dpotrf should succeed' );

	// Initial solve: A * X = B
	info = dpotrs( uplo, N, nrhs, AF, 1, N, 0, X, 1, N, 0 );
	assert.equal( info, 0, 'dpotrs should succeed' );

	return {
		'A': A,
		'AF': AF,
		'B': B,
		'X': X,
		'FERR': FERR,
		'BERR': BERR
	};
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

test( 'dporfs: basic_upper_3x3', function t() {

	const tc = basic_upper_3x3;
	const sys = setupSystem( 'upper', [
		4,
		2,
		1,
		2,
		5,
		3,
		1,
		3,
		6
	], [ 1, 1, 1 ], 3, 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const info = dporfs( 'upper', 3, 1, sys.A, 1, 3, 0, sys.AF, 1, 3, 0, sys.B, 1, 3, 0, sys.X, 1, 3, 0, sys.FERR, 1, 0, sys.BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( sys.X.subarray( 0, 3 ) ), tc.x, 1e-12, 'x' );
	assert.ok( sys.FERR[ 0 ] >= 0.0, 'FERR >= 0' );
	assert.ok( sys.BERR[ 0 ] >= 0.0, 'BERR >= 0' );
	assert.ok( sys.BERR[ 0 ] < 1e-10, 'BERR is small' );
});

test( 'dporfs: basic_lower_3x3', function t() {

	const tc = basic_lower_3x3;
	const sys = setupSystem( 'lower', [
		4,
		2,
		1,
		2,
		5,
		3,
		1,
		3,
		6
	], [ 1, 1, 1 ], 3, 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const info = dporfs( 'lower', 3, 1, sys.A, 1, 3, 0, sys.AF, 1, 3, 0, sys.B, 1, 3, 0, sys.X, 1, 3, 0, sys.FERR, 1, 0, sys.BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( sys.X.subarray( 0, 3 ) ), tc.x, 1e-12, 'x' );
	assert.ok( sys.FERR[ 0 ] >= 0.0, 'FERR >= 0' );
	assert.ok( sys.BERR[ 0 ] >= 0.0, 'BERR >= 0' );
	assert.ok( sys.BERR[ 0 ] < 1e-10, 'BERR is small' );
});

test( 'dporfs: multi_rhs_3x3', function t() {

	const tc = multi_rhs_3x3;
	const sys = setupSystem( 'upper', [
		4,
		2,
		1,
		2,
		5,
		3,
		1,
		3,
		6
	], [
		1,
		2,
		3,
		4,
		5,
		6
	], 3, 2 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const info = dporfs( 'upper', 3, 2, sys.A, 1, 3, 0, sys.AF, 1, 3, 0, sys.B, 1, 3, 0, sys.X, 1, 3, 0, sys.FERR, 1, 0, sys.BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( sys.X.subarray( 0, 6 ) ), tc.x, 1e-12, 'x' );
	assert.ok( sys.FERR[ 0 ] >= 0.0, 'FERR[0] >= 0' );
	assert.ok( sys.FERR[ 1 ] >= 0.0, 'FERR[1] >= 0' );
	assert.ok( sys.BERR[ 0 ] >= 0.0, 'BERR[0] >= 0' );
	assert.ok( sys.BERR[ 1 ] >= 0.0, 'BERR[1] >= 0' );
	assert.ok( sys.BERR[ 0 ] < 1e-10, 'BERR[0] is small' );
	assert.ok( sys.BERR[ 1 ] < 1e-10, 'BERR[1] is small' );
});

test( 'dporfs: n_zero', function t() {

	const tc = n_zero;
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const A = new Float64Array( 1 );
	const info = dporfs( 'upper', 0, 1, A, 1, 1, 0, A, 1, 1, 0, A, 1, 1, 0, A, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.equal( FERR[ 0 ], 0.0, 'FERR = 0' );
	assert.equal( BERR[ 0 ], 0.0, 'BERR = 0' );
});

test( 'dporfs: nrhs_zero', function t() {

	const tc = nrhs_zero;
	const A = new Float64Array( 9 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const info = dporfs( 'upper', 3, 0, A, 1, 3, 0, A, 1, 3, 0, A, 1, 3, 0, A, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.equal( info, tc.info, 'info' );
});

test( 'dporfs: illcond_5x5', function t() {

	const tc = illcond_5x5;
	const sys = setupSystem( 'upper', [
		100,
		10,
		1,
		0.1,
		0.01,
		10,
		100,
		10,
		1,
		0.1,
		1,
		10,
		100,
		10,
		1,
		0.1,
		1,
		10,
		100,
		10,
		0.01,
		0.1,
		1,
		10,
		100
	], [ 1, 2, 3, 4, 5 ], 5, 1 );
	const WORK = new Float64Array( 15 );
	const IWORK = new Int32Array( 5 );
	const info = dporfs( 'upper', 5, 1, sys.A, 1, 5, 0, sys.AF, 1, 5, 0, sys.B, 1, 5, 0, sys.X, 1, 5, 0, sys.FERR, 1, 0, sys.BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( sys.X.subarray( 0, 5 ) ), tc.x, 1e-12, 'x' );
	assert.ok( sys.FERR[ 0 ] >= 0.0, 'FERR >= 0' );
	assert.ok( sys.BERR[ 0 ] >= 0.0, 'BERR >= 0' );
	assert.ok( sys.BERR[ 0 ] < 1e-10, 'BERR is small' );
});

test( 'dporfs: perturbed solution triggers iterative refinement', function t() {
	let info;

	const A = new Float64Array([
		4,
		2,
		1,
		2,
		5,
		3,
		1,
		3,
		6
	]);
	const AF = new Float64Array( A );
	const B = new Float64Array([ 1, 1, 1 ]);
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	info = dpotrf( 'upper', 3, AF, 1, 3, 0 );
	assert.equal( info, 0, 'dpotrf should succeed' );
	X[ 0 ] = B[ 0 ];
	X[ 1 ] = B[ 1 ];
	X[ 2 ] = B[ 2 ];
	info = dpotrs( 'upper', 3, 1, AF, 1, 3, 0, X, 1, 3, 0 );
	assert.equal( info, 0, 'dpotrs should succeed' );
	X[ 0 ] += 1e-8;
	X[ 1 ] -= 1e-8;
	X[ 2 ] += 1e-8;
	info = dporfs( 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0, 'info = 0' );
	const tc = basic_upper_3x3;
	assertArrayClose( toArray( X ), tc.x, 1e-12, 'x after refinement' );
	assert.ok( BERR[ 0 ] < 1e-10, 'BERR is small after refinement' );
});

test( 'dporfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i |X(i)| with LSTRES reset to zero first; since max(|X|) = 0.5*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.5, -0.25, 0.125 ];
	const bs = [ 1.75, -0.375, 0.25 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const A = new Float64Array( [ 4, 1, 0, 1, 4, 1, 0, 1, 4 ] );
	const AF = new Float64Array( A );
	dpotrf( 'upper', 3, AF, 1, 3, 0 );
	for ( k = 0; k < 2; k++ ) {
		scale = ( k === 0 ) ? 1.0 : 8.0;
		const X = new Float64Array( 3 );
		const B = new Float64Array( 3 );
		for ( i = 0; i < 3; i++ ) {
			X[ i ] = scale * xs[ i ];
			B[ i ] = scale * bs[ i ];
		}
		const FERR = new Float64Array( 1 );
		const BERR = new Float64Array( 1 );
		const WORK = new Float64Array( 9 );
		const IWORK = new Int32Array( 3 );
		info = dporfs( 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'dporfs: N = 0 with nrhs > 0 zeroes FERR and BERR, as the reference\'s quick return does (ticket 0077)', function t() {
	const FERR = new Float64Array( [ 9.0, 9.0 ] );
	const BERR = new Float64Array( [ 9.0, 9.0 ] );
	const z = new Float64Array( 1 );
	const info = dporfs( 'upper', 0, 2, z, 1, 1, 0, z, 1, 1, 0, z, 1, 1, 0, z, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepEqual( Array.from( FERR ), [ 0.0, 0.0 ], 'FERR' );
	assert.deepEqual( Array.from( BERR ), [ 0.0, 0.0 ], 'BERR' );
});

test( 'dporfs: row 2 decoupled with B(2) = 0 takes the SAFE1 branch of BERR (X, BERR and FERR match the reference)', function t() {
	const cases = [ [ 'upper', safe1_upper ], [ 'lower', safe1_lower ] ];
	let FERR;
	let BERR;
	let info;
	let tc;
	let X;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ][ 1 ];
		X = new Float64Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = dporfs( cases[ i ][ 0 ], 3, 1, new Float64Array( tc.a ), 1, 3, 0, new Float64Array( tc.af ), 1, 3, 0, new Float64Array( tc.b ), 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 9 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ' info' );
		assertArrayClose( toArray( X ), tc.x, 1e-14, tc.name + ' x' );
		assert.ok( Math.abs( BERR[ 0 ] - tc.berr[ 0 ] ) <= 1e-14 * tc.berr[ 0 ], tc.name + ' berr ' + BERR[ 0 ] + ' vs ' + tc.berr[ 0 ] ); // eslint-disable-line max-len
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-12 * tc.ferr[ 0 ], tc.name + ' ferr ' + FERR[ 0 ] + ' vs ' + tc.ferr[ 0 ] ); // eslint-disable-line max-len
	}
});
