/* eslint-disable max-len, max-statements, function-call-argument-newline, function-paren-newline, max-statements-per-line, no-restricted-syntax, no-mixed-operators, require-jsdoc */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaed2 from './../lib/strided.js';

// FIXTURES //

import basic_n6 from './fixtures/basic_n6.json' with { type: 'json' };
import n0 from './fixtures/n0.json' with { type: 'json' };
import neg_rho from './fixtures/neg_rho.json' with { type: 'json' };
import small_z from './fixtures/small_z.json' with { type: 'json' };
import tol_ties_dense from './fixtures/tol_ties_dense.json' with { type: 'json' };
import close_eigenvalues from './fixtures/close_eigenvalues.json' with { type: 'json' };
import all_deflated from './fixtures/all_deflated.json' with { type: 'json' };
import n2 from './fixtures/n2.json' with { type: 'json' };
import n8_mixed from './fixtures/n8_mixed.json' with { type: 'json' };
import roundoff_close_eigenvalues from './fixtures/roundoff_close_eigenvalues.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are element-wise identical.
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Calls dlaed2 with simple column-major layout.
*
* @private
* @param {integer} N - problem size
* @param {integer} n1 - first sub-problem size
* @param {Float64Array} d - eigenvalues
* @param {Float64Array} Q - eigenvectors (N*N column-major)
* @param {Int32Array} INDXQ - sorting permutation (0-based)
* @param {number} rho - rank-1 cut weight
* @param {Float64Array} z - updating vector
* @returns {Object} result with all output arrays and info/K/rho
*/
function callDlaed2( N, n1, d, Q, INDXQ, rho, z ) {
	const k = new Int32Array( 1 );
	const rhoOut = new Float64Array( 1 );
	const DLAMBDA = new Float64Array( N );
	const COLTYP = new Int32Array( Math.max( N, 4 ) );
	const INDXP = new Int32Array( N );
	const INDXC = new Int32Array( N );
	const INDX = new Int32Array( N );
	const Q2 = new Float64Array( N * N );
	const w = new Float64Array( N );

	rhoOut[ 0 ] = rho;
	const result = dlaed2( k, N, n1, d, 1, 0, Q, 1, N, 0, INDXQ, 1, 0, rhoOut, z, 1, 0, DLAMBDA, 1, 0, w, 1, 0, Q2, 1, 0, INDX, 1, 0, INDXC, 1, 0, INDXP, 1, 0, COLTYP, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': result,
		'K': k[ 0 ],
		'rho': rhoOut[ 0 ],
		'd': d,
		'Q': Q,
		'z': z,
		'DLAMBDA': DLAMBDA,
		'w': w,
		'Q2': Q2,
		'INDX': INDX,
		'INDXC': INDXC,
		'INDXP': INDXP,
		'COLTYP': COLTYP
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

/**
* Converts the reference's 1-based index values to 0-based.
*
* @private
* @param {Array} arr - 1-based values from a Fortran fixture
* @returns {Array} 0-based values
*/
function minusOne( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] - 1 );
	}
	return out;
}

/**
* Asserts that the 0-based index arrays equal the reference fixture's 1-based ones minus one.
*
* @private
* @param {Object} r - result of `callDlaed2`
* @param {Object} tc - fixture
*/
function assertIndexArrays( r, tc ) {
	assert.deepEqual( toArray( r.INDX ), minusOne( tc.INDX ), 'INDX (0-based)' );
	assert.deepEqual( toArray( r.INDXC ), minusOne( tc.INDXC ), 'INDXC (0-based)' );
	assert.deepEqual( toArray( r.INDXP ), minusOne( tc.INDXP ), 'INDXP (0-based)' );
}

// TESTS //

test( 'main export is a function', function t() {
	assert.equal( typeof dlaed2, 'function' );
});

test( 'dlaed2: basic_n6 - no deflation; 0-based INDXQ, INDX, INDXC, INDXP match the reference minus one', function t() {

	const tc = basic_n6;
	const N = tc.N;
	const d = new Float64Array( [ 1.0, 3.0, 5.0, 2.0, 4.0, 6.0 ] );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1.0;
	Q[ 7 ] = 1.0;
	Q[ 14 ] = 1.0;
	Q[ 21 ] = 1.0;
	Q[ 28 ] = 1.0;
	Q[ 35 ] = 1.0;
	const INDXQ = new Int32Array( [ 0, 1, 2, 0, 1, 2 ] );
	const z = new Float64Array( [ 0.5, 0.6, 0.7, 0.4, 0.3, 0.2 ] );
	const r = callDlaed2( N, 3, d, Q, INDXQ, 1.0, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.DLAMBDA ), tc.DLAMBDA, 'DLAMBDA' );
	assertArrayEqual( toArray( r.w ), tc.W, 'W' );
	assertArrayEqual( toArray( r.Q.slice( 0, N * N ) ), tc.Q, 'Q' );
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
	assertArrayEqual( toArray( r.Q2 ).slice( 0, tc.Q2.length ), tc.Q2, 'Q2' );
	assert.deepEqual( toArray( INDXQ ), minusOne( tc.INDXQ ), 'INDXQ (0-based, second half shifted by N1)' );
});

test( 'dlaed2: n0 - quick return for empty matrix', function t() {
	const k = new Int32Array( 1 );
	const rhoOut = new Float64Array( 1 );

	const DLAMBDA = new Float64Array( 0 );
	const COLTYP = new Int32Array( 0 );
	const INDXQ = new Int32Array( 0 );
	const INDXP = new Int32Array( 0 );
	const INDXC = new Int32Array( 0 );
	const INDX = new Int32Array( 0 );
	const Q2 = new Float64Array( 0 );
	const d = new Float64Array( 0 );
	const Q = new Float64Array( 0 );
	const w = new Float64Array( 0 );
	const z = new Float64Array( 0 );
	const tc = n0;
	rhoOut[ 0 ] = 1.0;
	const result = dlaed2( k, 0, 0, d, 1, 0, Q, 1, 1, 0, INDXQ, 1, 0, rhoOut, z, 1, 0, DLAMBDA, 1, 0, w, 1, 0, Q2, 1, 0, INDX, 1, 0, INDXC, 1, 0, INDXP, 1, 0, COLTYP, 1, 0 ); // eslint-disable-line max-len
	assert.equal( result, tc.INFO, 'INFO' );
	assert.equal( k[ 0 ], 0, 'K' );
});

test( 'dlaed2: neg_rho - negative rho negates second half of z', function t() {

	const tc = neg_rho;
	const N = tc.N;
	const d = new Float64Array( [ 1.0, 4.0, 2.0, 5.0 ] );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1.0;
	Q[ 5 ] = 1.0;
	Q[ 10 ] = 1.0;
	Q[ 15 ] = 1.0;
	const INDXQ = new Int32Array( [ 0, 1, 0, 1 ] );
	const z = new Float64Array( [ 0.3, 0.5, 0.4, 0.6 ] );
	const r = callDlaed2( N, 2, d, Q, INDXQ, -2.0, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.DLAMBDA ), tc.DLAMBDA, 'DLAMBDA' );
	assertArrayEqual( toArray( r.w ), tc.W, 'W' );
	assertArrayEqual( toArray( r.Q.slice( 0, N * N ) ), tc.Q, 'Q' );
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
	assertArrayEqual( toArray( r.Q2 ).slice( 0, tc.Q2.length ), tc.Q2, 'Q2' );
});

test( 'dlaed2: small_z - deflation via small z component; 0-based index arrays match the reference minus one', function t() {

	const tc = small_z;
	const N = tc.N;
	const d = new Float64Array( [ 1.0, 3.0, 2.0, 5.0 ] );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1.0;
	Q[ 5 ] = 1.0;
	Q[ 10 ] = 1.0;
	Q[ 15 ] = 1.0;
	const INDXQ = new Int32Array( [ 0, 1, 0, 1 ] );
	const z = new Float64Array( [ 0.5, 1.0e-20, 0.4, 0.3 ] );
	const r = callDlaed2( N, 2, d, Q, INDXQ, 1.0, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.DLAMBDA.slice( 0, r.K ) ), tc.DLAMBDA.slice( 0, r.K ), 'DLAMBDA' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.w.slice( 0, r.K ) ), tc.W.slice( 0, r.K ), 'W' ); // eslint-disable-line max-len
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
});

test( 'dlaed2: close_eigenvalues - deflation via close eigenvalues; 0-based index arrays match the reference minus one', function t() { // eslint-disable-line max-len

	const tc = close_eigenvalues;
	const N = tc.N;
	const d = new Float64Array( [ 1.0, 3.0, 1.0 + 1.0e-16, 5.0 ] );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1.0;
	Q[ 5 ] = 1.0;
	Q[ 10 ] = 1.0;
	Q[ 15 ] = 1.0;
	const INDXQ = new Int32Array( [ 0, 1, 0, 1 ] );
	const z = new Float64Array( [ 0.5, 0.6, 0.4, 0.3 ] );
	const r = callDlaed2( N, 2, d, Q, INDXQ, 1.0, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.DLAMBDA.slice( 0, r.K ) ), tc.DLAMBDA.slice( 0, r.K ), 'DLAMBDA' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.w.slice( 0, r.K ) ), tc.W.slice( 0, r.K ), 'W' ); // eslint-disable-line max-len
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
});

test( 'dlaed2: all_deflated - all z components tiny', function t() {

	const tc = all_deflated;
	const N = tc.N;
	const d = new Float64Array( [ 1.0, 3.0, 2.0, 5.0 ] );
	const Q = new Float64Array( N * N );
	Q[ 0 ] = 1.0;
	Q[ 5 ] = 1.0;
	Q[ 10 ] = 1.0;
	Q[ 15 ] = 1.0;
	const INDXQ = new Int32Array( [ 0, 1, 0, 1 ] );
	const z = new Float64Array( [ 1.0e-20, 1.0e-20, 1.0e-20, 1.0e-20 ] );
	const r = callDlaed2( N, 2, d, Q, INDXQ, 1.0, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K = 0 (all deflated)' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.Q.slice( 0, N * N ) ), tc.Q, 'Q' );
});

test( 'dlaed2: n2 - minimal case N=2, N1=1', function t() {

	const tc = n2;
	const d = new Float64Array( [ 3.0, 1.0 ] );
	const Q = new Float64Array( 4 );
	Q[ 0 ] = 1.0;
	Q[ 3 ] = 1.0;
	const INDXQ = new Int32Array( [ 0, 0 ] );
	const z = new Float64Array( [ 0.7, 0.7 ] );
	const r = callDlaed2( 2, 1, d, Q, INDXQ, 0.5, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.DLAMBDA.slice( 0, r.K ) ), tc.DLAMBDA.slice( 0, r.K ), 'DLAMBDA' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.w.slice( 0, r.K ) ), tc.W.slice( 0, r.K ), 'W' ); // eslint-disable-line max-len
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
	assertArrayEqual( toArray( r.Q2 ).slice( 0, tc.Q2.length ), tc.Q2, 'Q2' );
});

test( 'dlaed2: n8_mixed - larger case with mixed deflation; 0-based index arrays match the reference minus one', function t() {
	let i;

	const tc = n8_mixed;
	const N = tc.N;
	const d = new Float64Array( [ 1.0, 3.0, 5.5, 7.0, 2.0, 4.0, 5.5 + 1.0e-16, 9.0 ] );
	const Q = new Float64Array( N * N );
	for ( i = 0; i < N; i += 1 ) {
		Q[ ( i * N ) + i ] = 1.0;
	}
	const INDXQ = new Int32Array( [ 0, 1, 2, 3, 0, 1, 2, 3 ] );
	const z = new Float64Array( [ 0.3, 0.4, 0.5, 0.2, 0.35, 0.45, 0.25, 0.15 ] );
	const r = callDlaed2( N, 4, d, Q, INDXQ, 1.5, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.DLAMBDA.slice( 0, r.K ) ), tc.DLAMBDA.slice( 0, r.K ), 'DLAMBDA' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.w.slice( 0, r.K ) ), tc.W.slice( 0, r.K ), 'W' ); // eslint-disable-line max-len
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
});

test( 'dlaed2: returns rho = ABS(2*rho)', function t() {
	let result;

	// Rho = 3.5 => returns ABS(2*3.5) = 7.0
	result = callDlaed2( 2, 1, new Float64Array( [ 1.0, 2.0 ] ), new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] ), new Int32Array( [ 0, 0 ] ), 3.5, new Float64Array( [ 0.5, 0.5 ] ) ); // eslint-disable-line max-len
	assert.strictEqual( result.rho, 7.0, 'rho=ABS(2*3.5)' );

	// Rho = -2.0 => returns ABS(2*(-2)) = 4.0
	result = callDlaed2( 2, 1, new Float64Array( [ 1.0, 2.0 ] ), new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] ), new Int32Array( [ 0, 0 ] ), -2.0, new Float64Array( [ 0.5, 0.5 ] ) ); // eslint-disable-line max-len
	assert.strictEqual( result.rho, 4.0, 'rho=ABS(2*(-2))' );
});

test( 'dlaed2: deflated D values sorted in increasing order', function t() {
	let i;

	const r = callDlaed2( 4, 2, new Float64Array( [ 1.0, 3.0, 2.0, 5.0 ] ), new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0 ] ), new Int32Array( [ 0, 1, 0, 1 ] ), 1.0, new Float64Array( [ 0.5, 1.0e-20, 0.4, 0.3 ] ) ); // eslint-disable-line max-len

	// Verify deflated D entries (from K+1 to N) are in increasing order
	for ( i = r.K; i < 3; i += 1 ) {
		assert.ok( r.d[ i ] <= r.d[ i + 1 ], 'D[' + i + '] <= D[' + ( i + 1 ) + ']: ' + r.d[ i ] + ' <= ' + r.d[ i + 1 ] ); // eslint-disable-line max-len
	}
});

test( 'dlaed2: roundoff_close_eigenvalues - rotation-deflated D(pj)*c**2 + D(nj)*s**2 matches the reference bit for bit', function t() { // eslint-disable-line max-len
	const tc = roundoff_close_eigenvalues;
	const N = tc.N;
	const d = new Float64Array( [ 0.731, 1.93, 3.17, 0.731 + 1.0e-16, 1.93 - 1.0e-16, 5.29 ] );
	const Q = new Float64Array( N * N );
	let i;
	for ( i = 0; i < N; i++ ) {
		Q[ i + ( i * N ) ] = 1.0;
	}
	const INDXQ = new Int32Array( [ 0, 1, 2, 0, 1, 2 ] );
	const z = new Float64Array( [ 0.47, 0.61, 0.13, 0.39, 0.29, 0.53 ] );
	const r = callDlaed2( N, tc.N1, d, Q, INDXQ, 0.83, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.DLAMBDA.slice( 0, r.K ) ), tc.DLAMBDA.slice( 0, r.K ), 'DLAMBDA' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.w.slice( 0, r.K ) ), tc.W.slice( 0, r.K ), 'W' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.Q ), tc.Q, 'Q' );
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
});

test( 'dlaed2: tol_ties_dense - deflation at exactly TOL, a tie and a swap in the deflated insertion sort, dense columns, non-identity Q; 0-based index arrays match the reference minus one', function t() { // eslint-disable-line max-len
	const tc = tol_ties_dense;
	const N = tc.N;
	const n1 = tc.N1;
	const zb = 1.2560739669470201e-15; // scales by 1/sqrt(2) to exactly TOL = 8*EPS
	const d = new Float64Array( [ -0.9, 0.2, 0.2, 0.6, 1.0, -0.95, 0.2, 0.6000001, 0.6000002, 0.8 ] ); // eslint-disable-line max-len
	const z = new Float64Array( [ 0.3, 1.0e-9, zb, 1.0e-12, 0.2, zb, 0.4, 1.0e-20, 0.3, 0.35 ] ); // eslint-disable-line max-len
	const INDXQ = new Int32Array( [ 0, 1, 2, 3, 4, 0, 1, 2, 3, 4 ] );
	const Q = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( ( i < n1 ) === ( j < n1 ) ) {
				Q[ i + ( j * N ) ] = 1.0 / ( 1 + i + ( 2 * j ) );
			}
		}
	}
	const r = callDlaed2( N, n1, d, Q, INDXQ, 0.5, z );
	assert.equal( r.info, tc.INFO, 'INFO' );
	assert.equal( r.K, tc.K, 'K' );
	assert.strictEqual( r.rho, tc.RHO, 'RHO' );
	assertArrayEqual( toArray( r.d ), tc.D, 'D' );
	assertArrayEqual( toArray( r.z ), tc.Z, 'Z' );
	assertArrayEqual( toArray( r.DLAMBDA.slice( 0, r.K ) ), tc.DLAMBDA.slice( 0, r.K ), 'DLAMBDA' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.w.slice( 0, r.K ) ), tc.W.slice( 0, r.K ), 'W' ); // eslint-disable-line max-len
	assertArrayEqual( toArray( r.Q2 ), tc.Q2, 'Q2' );
	assertArrayEqual( toArray( r.Q ), tc.Q, 'Q' );
	assert.deepEqual( toArray( r.COLTYP.slice( 0, 4 ) ), tc.COLTYP, 'COLTYP' );
	assertIndexArrays( r, tc );
	assert.deepEqual( toArray( INDXQ ), minusOne( tc.INDXQ ), 'INDXQ (0-based)' );
});
