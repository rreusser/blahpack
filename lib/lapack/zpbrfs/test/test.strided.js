/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpbtrf from './../../zpbtrf/lib/base.js';
import zpbrfs from './../lib/strided.js';

// FIXTURES //

import upper_kd1_3x3 from './fixtures/upper_kd1_3x3.json' with { type: 'json' };
import lower_kd1_3x3 from './fixtures/lower_kd1_3x3.json' with { type: 'json' };
import upper_kd2_3x3 from './fixtures/upper_kd2_3x3.json' with { type: 'json' };
import upper_kd1_nrhs2 from './fixtures/upper_kd1_nrhs2.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import lower_kd2_3x3 from './fixtures/lower_kd2_3x3.json' with { type: 'json' };
import perturbed_upper from './fixtures/perturbed_upper.json' with { type: 'json' };
import perturbed_lower from './fixtures/perturbed_lower.json' with { type: 'json' };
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
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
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
* Run zpbrfs for a standard test case with band matrix inputs from fixture.
*
* @private
* @param {Object} tc - test case from fixture
* @param {string} uplo - 'upper' or 'lower'
* @param {integer} N - order
* @param {integer} kd - bandwidth
* @param {integer} nrhs - number of RHS
* @param {integer} LDAB - leading dimension of AB
* @returns {Object} result object with info, x, ferr, berr
*/
function runCase( tc, uplo, N, kd, nrhs, LDAB ) {
	const RWORK = new Float64Array( N );
	const WORK = new Complex128Array( 2 * N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const AFB = new Complex128Array( tc.afb );
	const AB = new Complex128Array( tc.ab );
	const B = new Complex128Array( tc.b );
	const X = new Complex128Array( tc.x );

	const info = zpbrfs( uplo, N, kd, nrhs, AB, 1, LDAB, 0, AFB, 1, LDAB, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': info,
		'x': toArray( reinterpret( X, 0 ) ),
		'ferr': toArray( FERR ),
		'berr': toArray( BERR )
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

test( 'zpbrfs: upper_kd1_3x3', function t() {

	const tc = upper_kd1_3x3;
	const result = runCase( tc, 'upper', 3, 1, 1, 2 );
	assert.equal( result.info, tc.info );
	assertArrayClose( result.x, tc.x, 1e-13, 'x' );
	assertArrayClose( result.ferr, tc.ferr, 0.5, 'ferr' );
	assertArrayClose( result.berr, tc.berr, 0.5, 'berr' );
});

test( 'zpbrfs: lower_kd1_3x3', function t() {

	const tc = lower_kd1_3x3;
	const result = runCase( tc, 'lower', 3, 1, 1, 2 );
	assert.equal( result.info, tc.info );
	assertArrayClose( result.x, tc.x, 1e-13, 'x' );
	assertArrayClose( result.ferr, tc.ferr, 0.5, 'ferr' );
	assertArrayClose( result.berr, tc.berr, 0.5, 'berr' );
});

test( 'zpbrfs: upper_kd2_3x3', function t() {

	const tc = upper_kd2_3x3;
	const result = runCase( tc, 'upper', 3, 2, 1, 3 );
	assert.equal( result.info, tc.info );
	assertArrayClose( result.x, tc.x, 1e-13, 'x' );
	assertArrayClose( result.ferr, tc.ferr, 0.5, 'ferr' );
	assertArrayClose( result.berr, tc.berr, 0.5, 'berr' );
});

test( 'zpbrfs: upper_kd1_nrhs2', function t() {

	const tc = upper_kd1_nrhs2;
	const result = runCase( tc, 'upper', 3, 1, 2, 2 );
	assert.equal( result.info, tc.info );
	assertArrayClose( result.x, tc.x, 1e-13, 'x' );
	assertArrayClose( result.ferr, tc.ferr, 0.5, 'ferr' );
	assertArrayClose( result.berr, tc.berr, 0.5, 'berr' );
});

test( 'zpbrfs: n_zero', function t() {

	const RWORK = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const FERR = new Float64Array( [ -1.0 ] );
	const BERR = new Float64Array( [ -1.0 ] );
	const AB = new Complex128Array( 1 );
	const AFB = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const info = zpbrfs( 'upper', 0, 0, 1, AB, 1, 1, 0, AFB, 1, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( FERR[ 0 ], 0.0 );
	assert.equal( BERR[ 0 ], 0.0 );
});

test( 'zpbrfs: n_one', function t() {

	const tc = n_one;
	const RWORK = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const AB = new Complex128Array( [ 4.0, 0.0 ] );
	const AFB = new Complex128Array( [ 2.0, 0.0 ] );
	const B = new Complex128Array( [ 8.0, 4.0 ] );
	const X = new Complex128Array( tc.x );
	const info = zpbrfs( 'upper', 1, 0, 1, AB, 1, 1, 0, AFB, 1, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	const xv = reinterpret( X, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( toArray( xv ), tc.x, 1e-13, 'x' );
	assertArrayClose( toArray( FERR ), tc.ferr, 0.5, 'ferr' );
	assertArrayClose( toArray( BERR ), tc.berr, 0.5, 'berr' );
});

test( 'zpbrfs: lower_kd2_3x3', function t() {

	const tc = lower_kd2_3x3;
	const result = runCase( tc, 'lower', 3, 2, 1, 3 );
	assert.equal( result.info, tc.info );
	assertArrayClose( result.x, tc.x, 1e-13, 'x' );
	assertArrayClose( result.ferr, tc.ferr, 0.5, 'ferr' );
	assertArrayClose( result.berr, tc.berr, 0.5, 'berr' );
});

test( 'zpbrfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i CABS1(X(i)) with LSTRES reset to zero first; since max(CABS1(X)) = 0.75*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.25, 0.125, -0.125, 0.25, 0.5, -0.25 ];
	const bs = [ 0.875, 0.75, 0.25, 0.875, 1.875, -0.75 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const AB = new Complex128Array( [ 0, 0, 4, 0, 1, 0, 4, 0, 1, 0, 4, 0 ] );
	const AFB = new Complex128Array( reinterpret( AB, 0 ) );
	zpbtrf( 'upper', 3, 1, AFB, 1, 2, 0 );
	for ( k = 0; k < 2; k++ ) {
		scale = ( k === 0 ) ? 1.0 : 8.0;
		const X = new Complex128Array( 3 );
		const B = new Complex128Array( 3 );
		const xv = reinterpret( X, 0 );
		const bv = reinterpret( B, 0 );
		for ( i = 0; i < 6; i++ ) {
			xv[ i ] = scale * xs[ i ];
			bv[ i ] = scale * bs[ i ];
		}
		const FERR = new Float64Array( 1 );
		const BERR = new Float64Array( 1 );
		const WORK = new Complex128Array( 6 );
		const RWORK = new Float64Array( 3 );
		info = zpbrfs( 'upper', 3, 1, 1, AB, 1, 2, 0, AFB, 1, 2, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'zpbrfs: perturbed X, N=5, kd=2, and the SAFE1 branch (X, BERR and FERR match the reference)', function t() {
	const cases = [ perturbed_upper, perturbed_lower, safe1_upper, safe1_lower ];
	let FERR;
	let BERR;
	let info;
	let uplo;
	let tc;
	let xv;
	let X;
	let i;
	let k;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ];
		uplo = ( tc.name.indexOf( 'upper' ) >= 0 ) ? 'upper' : 'lower';
		X = new Complex128Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = zpbrfs( uplo, 5, 2, 1, new Complex128Array( tc.ab ), 1, 3, 0, new Complex128Array( tc.afb ), 1, 3, 0, new Complex128Array( tc.b ), 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 10 ), 1, 0, new Float64Array( 5 ), 1, 0 );
		assert.equal( info, tc.info, tc.name );
		xv = reinterpret( X, 0 );
		for ( k = 0; k < tc.x.length; k++ ) {
			assert.ok( Math.abs( xv[ k ] - tc.x[ k ] ) <= 1e-14 * Math.abs( tc.x[ k ] ), tc.name + ' x[' + k + ']' );
		}
		assert.ok( Math.abs( BERR[ 0 ] - tc.berr[ 0 ] ) <= 1e-13 * tc.berr[ 0 ], tc.name + ' berr ' + BERR[ 0 ] + ' vs ' + tc.berr[ 0 ] );
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-13 * tc.ferr[ 0 ], tc.name + ' ferr ' + FERR[ 0 ] + ' vs ' + tc.ferr[ 0 ] );
	}
});
