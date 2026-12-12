/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsymv from '../../../blas/dsymv/lib/base.js';
import dsytrf from './../../dsytrf/lib/base.js';
import dsytrs from './../../dsytrs/lib/base.js';
import dsyrfs from './../lib/strided.js';
import safe1_upper from './fixtures/safe1_upper.json' with { type: 'json' };
import safe1_lower from './fixtures/safe1_lower.json' with { type: 'json' };
import upper_3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import lower_3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import hilbert_upper from './fixtures/hilbert_upper.json' with { type: 'json' };


// FUNCTIONS //

/**
* Asserts that each element of `actual` is within a relative tolerance of the corresponding element of `expected` (absolute when the expected value is zero).
*
* @private
* @param {Collection} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - message prefix
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr;
	let i;
	assert.ok( actual.length >= expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( Math.abs( expected[ i ] ) || 1.0 );
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Asserts that a refined solve matches a reference fixture case (info, X, FERR and BERR).
*
* @private
* @param {Object} result - result from `solveAndRefine`
* @param {Object} tc - fixture case
*/
function assertMatchesFixture( result, tc ) {
	assert.equal( result.info, tc.info, tc.name + ' info' );
	assertArrayClose( result.x, tc.x, 1e-14, tc.name + ' x' );
	assertArrayClose( result.ferr, tc.ferr, 1e-12, tc.name + ' ferr' );
	assertArrayClose( result.berr, tc.berr, 1e-12, tc.name + ' berr' );
}

/**
* Compute ||A_x - b||_inf / (||A||_inf _ ||x||_inf _ N _ eps).
* Returns the backward error ratio.
*/
function residualCheck( uplo, N, A, x, b ) {
	let normX, maxR;
	const r = new Float64Array( N );
	let i;

	// r = b
	for ( i = 0; i < N; i++ ) {
		r[ i ] = b[ i ];
	}
	// r = A*x - b = -1*A*x + 1*r => r = b - A*x
	dsymv( uplo, N, -1.0, A, 1, N, 0, x, 1, 0, 1.0, r, 1, 0 );

	maxR = 0.0;
	normX = 0.0;
	for ( i = 0; i < N; i++ ) {
		maxR = Math.max( maxR, Math.abs( r[ i ] ) );
		normX = Math.max( normX, Math.abs( x[ i ] ) );
	}
	return maxR / ( normX || 1.0 );
}

/**
* Helper: factorize symmetric matrix, solve, then refine.
*
* @param {string} uplo - 'upper' or 'lower'
* @param {number} N - matrix order
* @param {number} nrhs - number of right-hand sides
* @param {Float64Array} A - original symmetric matrix (column-major, N*N)
* @param {Float64Array} b - right-hand side matrix (column-major, N*nrhs)
* @returns {Object} result with info, x, ferr, berr
*/
function solveAndRefine( uplo, N, nrhs, A, b ) {
	const IWORK = new Int32Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IPIV = new Int32Array( N );
	let info;
	const AF = new Float64Array( N * N );
	const X = new Float64Array( N * nrhs );
	let i;

	for ( i = 0; i < N * N; i++ ) {
		AF[ i ] = A[ i ];
	}
	for ( i = 0; i < N * nrhs; i++ ) {
		X[ i ] = b[ i ];
	}

	info = dsytrf( uplo, N, AF, 1, N, 0, IPIV, 1, 0, new Float64Array( Math.max( 1, N * 32 ) ), 1, 0 );
	if ( info !== 0 ) {
		return {
			'info': info,
			'x': X,
			'ferr': FERR,
			'berr': BERR,
			'factInfo': info
		};
	}

	dsytrs( uplo, N, nrhs, AF, 1, N, 0, IPIV, 1, 0, X, 1, N, 0 );
	info = dsyrfs( uplo, N, nrhs, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, b, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': info,
		'x': X,
		'ferr': FERR,
		'berr': BERR
	};
}


// TESTS //

test( 'dsyrfs: upper_3x3 - single RHS', function t() {

	const A = new Float64Array([
		4.0,
		0.0,
		0.0,
		2.0,
		5.0,
		0.0,
		1.0,
		3.0,
		6.0
	]);
	const b = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const result = solveAndRefine( 'upper', 3, 1, A, b );
	assertMatchesFixture( result, upper_3x3 );
	const resid = residualCheck( 'upper', 3, A, result.x, b );
	assert.ok( resid < 1e-14, 'residual should be near machine epsilon, got ' + resid ); // eslint-disable-line max-len
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be tiny, got ' + result.berr[ 0 ] ); // eslint-disable-line max-len
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] ); // eslint-disable-line max-len
});

test( 'dsyrfs: lower_3x3 - single RHS', function t() {

	const A = new Float64Array([
		4.0,
		2.0,
		1.0,
		0.0,
		5.0,
		3.0,
		0.0,
		0.0,
		6.0
	]);
	const b = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const result = solveAndRefine( 'lower', 3, 1, A, b );
	assertMatchesFixture( result, lower_3x3 );
	const resid = residualCheck( 'lower', 3, A, result.x, b );
	assert.ok( resid < 1e-14, 'residual should be near machine epsilon, got ' + resid ); // eslint-disable-line max-len
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be tiny, got ' + result.berr[ 0 ] ); // eslint-disable-line max-len
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] ); // eslint-disable-line max-len
});

test( 'dsyrfs: multi_rhs - two right-hand sides', function t() {

	const A = new Float64Array([
		4.0,
		0.0,
		0.0,
		2.0,
		5.0,
		0.0,
		1.0,
		3.0,
		6.0
	]);
	const b = new Float64Array([ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 ]);
	const result = solveAndRefine( 'upper', 3, 2, A, b );
	const x1 = new Float64Array( result.x.buffer, 0, 3 );
	const x2 = new Float64Array( result.x.buffer, 3 * 8, 3 );
	const b1 = new Float64Array([ 1.0, 0.0, 0.0 ]);
	const b2 = new Float64Array([ 0.0, 1.0, 0.0 ]);
	assertMatchesFixture( result, multi_rhs );
	const resid1 = residualCheck( 'upper', 3, A, x1, b1 );
	const resid2 = residualCheck( 'upper', 3, A, x2, b2 );
	assert.ok( resid1 < 1e-14, 'residual for RHS 1: ' + resid1 );
	assert.ok( resid2 < 1e-14, 'residual for RHS 2: ' + resid2 );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr[0]: ' + result.berr[ 0 ] );
	assert.ok( result.berr[ 1 ] < 1e-13, 'berr[1]: ' + result.berr[ 1 ] );
});

test( 'dsyrfs: N=0 quick return', function t() {

	const FERR = new Float64Array([ 999.0 ]);
	const BERR = new Float64Array([ 999.0 ]);
	const WORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 1 );
	const A = new Float64Array( 1 );
	const AF = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const info = dsyrfs( 'upper', 0, 1, A, 1, 1, 0, AF, 1, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, n_zero.info );
	assert.equal( FERR[ 0 ], 0.0, 'FERR should be zero for N=0' );
	assert.equal( BERR[ 0 ], 0.0, 'BERR should be zero for N=0' );
});

test( 'dsyrfs: NRHS=0 quick return', function t() {

	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const A = new Float64Array( 9 );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( 3 );
	const X = new Float64Array( 3 );
	const info = dsyrfs( 'upper', 3, 0, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, nrhs_zero.info );
});

test( 'dsyrfs: 1x1 system', function t() {

	const A = new Float64Array([ 5.0 ]);
	const b = new Float64Array([ 10.0 ]);
	const result = solveAndRefine( 'upper', 1, 1, A, b );
	assertMatchesFixture( result, one_by_one );
	assert.ok( Math.abs( result.x[ 0 ] - 2.0 ) < 1e-14, 'x should be 2.0, got ' + result.x[ 0 ] ); // eslint-disable-line max-len
	assert.ok( result.berr[ 0 ] <= 1e-14, 'berr should be ~0' );
});

test( 'dsyrfs: ill-conditioned Hilbert upper', function t() {

	const A = new Float64Array([
		1.0,
		0.0,
		0.0,
		0.5,
		1.0 / 3.0,
		0.0,
		1.0 / 3.0,
		0.25,
		0.2
	]);
	const b = new Float64Array([ 1.0, 1.0, 1.0 ]);
	const result = solveAndRefine( 'upper', 3, 1, A, b );
	assertMatchesFixture( result, hilbert_upper );
	const resid = residualCheck( 'upper', 3, A, result.x, b );
	assert.ok( resid < 1e-10, 'residual for Hilbert matrix: ' + resid );
	assert.ok( result.ferr[ 0 ] < 1e-8, 'ferr should reflect ill-conditioning, got ' + result.ferr[ 0 ] ); // eslint-disable-line max-len
});

test( 'dsyrfs: lower with non-trivial pivoting (indefinite matrix)', function t() { // eslint-disable-line max-len

	const A = new Float64Array([
		1.0,
		2.0,
		3.0,
		0.0,
		-1.0,
		4.0,
		0.0,
		0.0,
		0.0
	]);
	const b = new Float64Array([ 6.0, 5.0, 7.0 ]);
	const result = solveAndRefine( 'lower', 3, 1, A, b );
	assert.equal( result.info, 0 );
	const resid = residualCheck( 'lower', 3, A, result.x, b );
	assert.ok( resid < 1e-13, 'residual for indefinite matrix: ' + resid );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr: ' + result.berr[ 0 ] );
});

test( 'dsyrfs: perturbed solution triggers iterative refinement', function t() {
	let info, i;

	const A = new Float64Array([
		4.0,
		0.0,
		0.0,
		2.0,
		5.0,
		0.0,
		1.0,
		3.0,
		6.0
	]);
	const b = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const AF = new Float64Array( 9 );
	const X = new Float64Array( 3 );
	const IPIV = new Int32Array( 3 );
	for ( i = 0; i < 9; i++ ) {
		AF[ i ] = A[ i ];
	}
	info = dsytrf( 'upper', 3, AF, 1, 3, 0, IPIV, 1, 0, new Float64Array( Math.max( 1, 3 * 32 ) ), 1, 0 );
	assert.equal( info, 0 );
	X[ 0 ] = b[ 0 ];
	X[ 1 ] = b[ 1 ];
	X[ 2 ] = b[ 2 ];
	dsytrs( 'upper', 3, 1, AF, 1, 3, 0, IPIV, 1, 0, X, 1, 3, 0 );
	X[ 0 ] += 1e-8;
	X[ 1 ] -= 1e-8;
	X[ 2 ] += 1e-8;
	info = dsyrfs( 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, b, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const resid = residualCheck( 'upper', 3, A, X, b );
	assert.ok( resid < 1e-14, 'refinement should recover accurate solution, residual: ' + resid ); // eslint-disable-line max-len
});

test( 'dsyrfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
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
	const IPIV = new Int32Array( 3 );
	dsytrf( 'upper', 3, AF, 1, 3, 0, IPIV, 1, 0, new Float64Array( 64 ), 1, 0 );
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
		info = dsyrfs( 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'dsyrfs: a decoupled row with X(i) = B(i) = 0 takes the SAFE1 branch of BERR (matches the reference)', function t() {
	const cases = [ safe1_upper, safe1_lower ];
	let FERR;
	let BERR;
	let IPIV;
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
		IPIV = new Int32Array( 5 );
		for ( k = 0; k < 5; k++ ) {
			IPIV[ k ] = tc.ipiv[ k ] - 1; // all 1x1 pivots, no interchanges
		}
		X = new Float64Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = dsyrfs( uplo, 5, 1, new Float64Array( tc.a ), 1, 5, 0, new Float64Array( tc.af ), 1, 5, 0, IPIV, 1, 0, new Float64Array( tc.b ), 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 15 ), 1, 0, new Int32Array( 5 ), 1, 0 );
		assert.equal( info, tc.info, tc.name );
		xv = X;
		for ( k = 0; k < tc.x.length; k++ ) {
			assert.strictEqual( xv[ k ], tc.x[ k ], tc.name + ' x[' + k + ']' );
		}
		assert.strictEqual( BERR[ 0 ], tc.berr[ 0 ], tc.name + ' berr' );
		assert.strictEqual( FERR[ 0 ], tc.ferr[ 0 ], tc.name + ' ferr' );
	}
});
