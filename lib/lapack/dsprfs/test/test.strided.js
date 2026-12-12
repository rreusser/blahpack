/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dspmv from '../../../blas/dspmv/lib/base.js';
import dsptrf from './../../dsptrf/lib/base.js';
import dsptrs from './../../dsptrs/lib/base.js';
import dsprfs from './../lib/strided.js';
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
* Asserts that a computed result matches a reference fixture case: `info` exactly, `x` to a relative tolerance of 1e-14, and `ferr`/`berr` exactly (as the SAFE1 cases do).
*
* @private
* @param {Object} result - result with info, x, ferr, berr
* @param {Object} tc - fixture case
*/
function assertFixture( result, tc ) {
	let i;
	assert.equal( result.info, tc.info, tc.name + ' info' );
	assert.equal( result.x.length, tc.x.length, tc.name + ' x length' );
	for ( i = 0; i < tc.x.length; i++ ) {
		assert.ok( Math.abs( result.x[ i ] - tc.x[ i ] ) <= 1e-14 * ( ( tc.x[ i ] === 0.0 ) ? 1.0 : Math.abs( tc.x[ i ] ) ), tc.name + ' x[' + i + ']: expected ' + tc.x[ i ] + ', got ' + result.x[ i ] ); // eslint-disable-line max-len
	}
	for ( i = 0; i < tc.ferr.length; i++ ) {
		assert.strictEqual( result.ferr[ i ], tc.ferr[ i ], tc.name + ' ferr[' + i + ']' );
		assert.strictEqual( result.berr[ i ], tc.berr[ i ], tc.name + ' berr[' + i + ']' );
	}
}

/**
* Compute ||A*x - b||_inf / (||x||_inf || 1) for symmetric packed A.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {number} N - matrix order
* @param {Float64Array} AP - packed symmetric matrix
* @param {Float64Array} x - solution vector
* @param {Float64Array} b - right-hand side vector
* @returns {number} backward error ratio
*/
function residualCheck( uplo, N, AP, x, b ) {
	let normX, maxR;
	const r = new Float64Array( N );
	let i;

	// r = b
	for ( i = 0; i < N; i++ ) {
		r[ i ] = b[ i ];
	}
	// r = b - A*x using dspmv: r := -1*A*x + 1*r
	dspmv( uplo, N, -1.0, AP, 1, 0, x, 1, 0, 1.0, r, 1, 0 );

	maxR = 0.0;
	normX = 0.0;
	for ( i = 0; i < N; i++ ) {
		maxR = Math.max( maxR, Math.abs( r[ i ] ) );
		normX = Math.max( normX, Math.abs( x[ i ] ) );
	}
	return maxR / ( normX || 1.0 );
}

/**
* Helper: factorize symmetric packed matrix, solve, then refine.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {number} N - matrix order
* @param {number} nrhs - number of right-hand sides
* @param {Float64Array} AP - original symmetric packed matrix, length N*(N+1)/2
* @param {Float64Array} b - right-hand side matrix (column-major, N*nrhs)
* @returns {Object} result with info, x, ferr, berr
*/
function solveAndRefine( uplo, N, nrhs, AP, b ) {
	const IWORK = new Int32Array( N );
	const plen = ( N * ( N + 1 ) ) / 2;
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IPIV = new Int32Array( N );
	let info;
	const AFP = new Float64Array( plen );
	const X = new Float64Array( N * nrhs );
	let i;

	for ( i = 0; i < plen; i++ ) {
		AFP[ i ] = AP[ i ];
	}
	for ( i = 0; i < N * nrhs; i++ ) {
		X[ i ] = b[ i ];
	}

	info = dsptrf( uplo, N, AFP, 1, 0, IPIV, 1, 0 );
	if ( info !== 0 ) {
		return {
			'info': info,
			'x': X,
			'ferr': FERR,
			'berr': BERR,
			'factInfo': info
		};
	}

	dsptrs( uplo, N, nrhs, AFP, 1, 0, IPIV, 1, 0, X, 1, N, 0 );
	info = dsprfs( uplo, N, nrhs, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, b, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len

	return {
		'info': info,
		'x': X,
		'ferr': FERR,
		'berr': BERR
	};
}


// TESTS //

test( 'dsprfs: upper_3x3 - single RHS', function t() {

	const AP = new Float64Array([ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ]);
	const b = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const result = solveAndRefine( 'upper', 3, 1, AP, b );
	assertFixture( result, upper_3x3 );
	const resid = residualCheck( 'upper', 3, AP, result.x, b );
	assert.ok( resid < 1e-14, 'residual should be near machine epsilon, got ' + resid ); // eslint-disable-line max-len
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be tiny, got ' + result.berr[ 0 ] ); // eslint-disable-line max-len
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] ); // eslint-disable-line max-len
});

test( 'dsprfs: lower_3x3 - single RHS', function t() {

	const AP = new Float64Array([ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ]);
	const b = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const result = solveAndRefine( 'lower', 3, 1, AP, b );
	assertFixture( result, lower_3x3 );
	const resid = residualCheck( 'lower', 3, AP, result.x, b );
	assert.ok( resid < 1e-14, 'residual should be near machine epsilon, got ' + resid ); // eslint-disable-line max-len
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be tiny, got ' + result.berr[ 0 ] ); // eslint-disable-line max-len
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] ); // eslint-disable-line max-len
});

test( 'dsprfs: multi_rhs - two right-hand sides', function t() {

	const AP = new Float64Array([ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ]);
	const b = new Float64Array([ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 ]);
	const result = solveAndRefine( 'upper', 3, 2, AP, b );
	const x1 = new Float64Array( result.x.buffer, 0, 3 );
	const x2 = new Float64Array( result.x.buffer, 3 * 8, 3 );
	const b1 = new Float64Array([ 1.0, 0.0, 0.0 ]);
	const b2 = new Float64Array([ 0.0, 1.0, 0.0 ]);
	assertFixture( result, multi_rhs );
	const resid1 = residualCheck( 'upper', 3, AP, x1, b1 );
	const resid2 = residualCheck( 'upper', 3, AP, x2, b2 );
	assert.ok( resid1 < 1e-14, 'residual for RHS 1: ' + resid1 );
	assert.ok( resid2 < 1e-14, 'residual for RHS 2: ' + resid2 );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr[0]: ' + result.berr[ 0 ] );
	assert.ok( result.berr[ 1 ] < 1e-13, 'berr[1]: ' + result.berr[ 1 ] );
});

test( 'dsprfs: N=0 quick return', function t() {

	const FERR = new Float64Array([ 999.0 ]);
	const BERR = new Float64Array([ 999.0 ]);
	const WORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 1 );
	const AP = new Float64Array( 1 );
	const AFP = new Float64Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const info = dsprfs( 'upper', 0, 1, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, n_zero.info );
	assert.equal( FERR[ 0 ], n_zero.ferr[ 0 ], 'FERR should be zero for N=0' );
	assert.equal( BERR[ 0 ], n_zero.berr[ 0 ], 'BERR should be zero for N=0' );
});

test( 'dsprfs: NRHS=0 quick return', function t() {

	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const AP = new Float64Array( 6 );
	const AFP = new Float64Array( 6 );
	const IPIV = new Int32Array( 3 );
	const B = new Float64Array( 3 );
	const X = new Float64Array( 3 );
	const info = dsprfs( 'upper', 3, 0, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, nrhs_zero.info );
});

test( 'dsprfs: 1x1 system', function t() {

	const AP = new Float64Array([ 5.0 ]);
	const b = new Float64Array([ 10.0 ]);
	const result = solveAndRefine( 'upper', 1, 1, AP, b );
	assertFixture( result, one_by_one );
	assert.ok( Math.abs( result.x[ 0 ] - 2.0 ) < 1e-14, 'x should be 2.0, got ' + result.x[ 0 ] ); // eslint-disable-line max-len
	assert.ok( result.berr[ 0 ] <= 1e-14, 'berr should be ~0' );
});

test( 'dsprfs: ill-conditioned Hilbert upper', function t() {

	const AP = new Float64Array([ 1.0, 0.5, 1.0 / 3.0, 1.0 / 3.0, 0.25, 0.2 ]);
	const b = new Float64Array([ 1.0, 1.0, 1.0 ]);
	const result = solveAndRefine( 'upper', 3, 1, AP, b );
	assertFixture( result, hilbert_upper );
	const resid = residualCheck( 'upper', 3, AP, result.x, b );
	assert.ok( resid < 1e-10, 'residual for Hilbert matrix: ' + resid );
	assert.ok( result.ferr[ 0 ] < 1e-8, 'ferr should reflect ill-conditioning, got ' + result.ferr[ 0 ] ); // eslint-disable-line max-len
});

test( 'dsprfs: lower with indefinite matrix', function t() {

	const AP = new Float64Array([ 1.0, 2.0, 3.0, -1.0, 4.0, 0.0 ]);
	const b = new Float64Array([ 6.0, 5.0, 7.0 ]);
	const result = solveAndRefine( 'lower', 3, 1, AP, b );
	assert.equal( result.info, 0 );
	const resid = residualCheck( 'lower', 3, AP, result.x, b );
	assert.ok( resid < 1e-13, 'residual for indefinite matrix: ' + resid );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr: ' + result.berr[ 0 ] );
});

test( 'dsprfs: perturbed solution triggers iterative refinement', function t() {
	let info, i;

	const AP = new Float64Array([ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ]);
	const b = new Float64Array([ 1.0, 2.0, 3.0 ]);
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const AFP = new Float64Array( 6 );
	const X = new Float64Array( 3 );
	const IPIV = new Int32Array( 3 );
	for ( i = 0; i < 6; i++ ) {
		AFP[ i ] = AP[ i ];
	}
	info = dsptrf( 'upper', 3, AFP, 1, 0, IPIV, 1, 0 );
	assert.equal( info, 0 );
	X[ 0 ] = b[ 0 ];
	X[ 1 ] = b[ 1 ];
	X[ 2 ] = b[ 2 ];
	dsptrs( 'upper', 3, 1, AFP, 1, 0, IPIV, 1, 0, X, 1, 3, 0 );
	X[ 0 ] += 1e-8;
	X[ 1 ] -= 1e-8;
	X[ 2 ] += 1e-8;
	info = dsprfs( 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, b, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const resid = residualCheck( 'upper', 3, AP, X, b );
	assert.ok( resid < 1e-14, 'refinement should recover accurate solution, residual: ' + resid ); // eslint-disable-line max-len
});

test( 'dsprfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i |X(i)| with LSTRES reset to zero first; since max(|X|) = 0.5*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.5, -0.25, 0.125 ];
	const bs = [ 1.75, -0.375, 0.25 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const AP = new Float64Array( [ 4, 1, 4, 0, 1, 4 ] );
	const AFP = new Float64Array( AP );
	const IPIV = new Int32Array( 3 );
	dsptrf( 'upper', 3, AFP, 1, 0, IPIV, 1, 0 );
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
		info = dsprfs( 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'dsprfs: a decoupled row with X(i) = B(i) = 0 takes the SAFE1 branch of BERR (matches the reference)', function t() {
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
		info = dsprfs( uplo, 5, 1, new Float64Array( tc.ap ), 1, 0, new Float64Array( tc.afp ), 1, 0, IPIV, 1, 0, new Float64Array( tc.b ), 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 15 ), 1, 0, new Int32Array( 5 ), 1, 0 );
		assert.equal( info, tc.info, tc.name );
		xv = X;
		for ( k = 0; k < tc.x.length; k++ ) {
			assert.strictEqual( xv[ k ], tc.x[ k ], tc.name + ' x[' + k + ']' );
		}
		assert.strictEqual( BERR[ 0 ], tc.berr[ 0 ], tc.name + ' berr' );
		assert.strictEqual( FERR[ 0 ], tc.ferr[ 0 ], tc.name + ' ferr' );
	}
});
