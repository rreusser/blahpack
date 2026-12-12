/* eslint-disable no-restricted-syntax, no-mixed-operators, max-lines, max-params */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsbgvx from './../lib/strided.js';
import base from './../lib/base.js';

// FIXTURES //

import v_a_u_n5_ka2_kb1 from './fixtures/v_a_u_n5_ka2_kb1.json' with { type: 'json' };
import n_a_u_n5_ka2_kb1 from './fixtures/n_a_u_n5_ka2_kb1.json' with { type: 'json' };
import v_a_l_n5_ka2_kb1 from './fixtures/v_a_l_n5_ka2_kb1.json' with { type: 'json' };
import v_v_u_n5_ka2_kb1 from './fixtures/v_v_u_n5_ka2_kb1.json' with { type: 'json' };
import v_i_u_n5_ka2_kb1 from './fixtures/v_i_u_n5_ka2_kb1.json' with { type: 'json' };
import n_v_l_n5_ka2_kb1 from './fixtures/n_v_l_n5_ka2_kb1.json' with { type: 'json' };
import n_i_l_n5_ka2_kb1 from './fixtures/n_i_l_n5_ka2_kb1.json' with { type: 'json' };
import n1_v_a from './fixtures/n1_v_a.json' with { type: 'json' };
import diag_n3 from './fixtures/diag_n3.json' with { type: 'json' };
import v_i_u_n5_fast from './fixtures/v_i_u_n5_fast.json' with { type: 'json' };
import n_i_u_n5_fast from './fixtures/n_i_u_n5_fast.json' with { type: 'json' };
import v_i_u_n5_single from './fixtures/v_i_u_n5_single.json' with { type: 'json' };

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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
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
* Returns the upper-band-storage A matrix (N=5, KA=2, LDAB=3).
*
* @private
* @returns {Float64Array} band matrix A
*/
function bandAUpper5() {
	// Band A upper storage, Fortran column-major with LDAB=3
	return new Float64Array([
		0, 0, 10, 0, 1, 8, 0.5, 2, 6, 0.3, 1.5, 9, 0.4, 1, 7
	]);
}

/**
* Returns the lower-band-storage A matrix (N=5, KA=2, LDAB=3).
*
* @private
* @returns {Float64Array} band matrix A
*/
function bandALower5() {
	// Band A lower storage:
	return new Float64Array([
		10, 1, 0.5, 8, 2, 0.3, 6, 1.5, 0.4, 9, 1, 0, 7, 0, 0
	]);
}

/**
* Returns the upper-band-storage B matrix (N=5, KB=1, LDBB=2).
*
* @private
* @returns {Float64Array} band matrix B
*/
function bandBUpper5() {
	// Band B upper storage:
	return new Float64Array([
		0, 4, 0.2, 5, 0.3, 3, 0.1, 6, 0.2, 4
	]);
}

/**
* Returns the lower-band-storage B matrix (N=5, KB=1, LDBB=2).
*
* @private
* @returns {Float64Array} band matrix B
*/
function bandBLower5() {
	// Band B lower storage:
	return new Float64Array([
		4, 0.2, 5, 0.3, 3, 0.1, 6, 0.2, 4, 0
	]);
}

/**
* Runs dsbgvx with standard workspace allocation.
*
* @private
* @param {string} jobz - job type
* @param {string} range - range type
* @param {string} uplo - triangle
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} ka - bandwidth of A
* @param {NonNegativeInteger} kb - bandwidth of B
* @param {Float64Array} AB - band matrix A
* @param {Float64Array} BB - band matrix B
* @param {number} vl - lower bound
* @param {number} vu - upper bound
* @param {integer} il - lower index
* @param {integer} iu - upper index
* @param {number} abstol - tolerance
* @returns {Object} results
*/
function runDsbgvx( jobz, range, uplo, N, ka, kb, AB, BB, vl, vu, il, iu, abstol ) { // eslint-disable-line max-len
	const m = new Int32Array( 1 );
	const IWORK = new Int32Array( Math.max( (5 * N) + 10, 1 ) );
	const IFAIL = new Int32Array( Math.max( N, 1 ) );
	const WORK = new Float64Array( Math.max( (7 * N) + 100, 1 ) );
	const LDAB = ka + 1;
	const LDBB = kb + 1;
	const w = new Float64Array( Math.max( N, 1 ) );
	const Q = new Float64Array( Math.max( N * N, 1 ) );
	const Z = new Float64Array( Math.max( N * N, 1 ) );

	const info = dsbgvx( jobz, range, uplo, N, ka, kb, AB, 1, LDAB, 0, BB, 1, LDBB, 0, Q, 1, N, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': w,
		'Z': Z,
		'Q': Q,
		'IFAIL': IFAIL
	};
}

/**
* Asserts that IFAIL matches a reference fixture's `ifail` in the JS convention: 0-based indices, -1 where the reference stores 0 ('none').
*
* @private
* @param {Int32Array} IFAIL - computed IFAIL
* @param {Object} tc - fixture (no-op when it has no `ifail`)
*/
function assertIfail( IFAIL, tc ) {
	let i;
	if ( !tc.ifail ) {
		return;
	}
	for ( i = 0; i < tc.ifail.length; i++ ) {
		assert.equal( IFAIL[ i ], ( tc.ifail[ i ] === 0 ) ? -1 : tc.ifail[ i ] - 1, 'IFAIL[' + i + '] (reference ' + tc.ifail[ i ] + ')' );
	}
}

// TESTS //

test( 'dsbgvx is a function', function t() {
	assert.equal( typeof dsbgvx, 'function' );
});

test( 'dsbgvx: V, A, U, N=5, KA=2, KB=1 (all eigenvalues + vectors)', function t() {
	const tc = v_a_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'compute-vectors', 'all', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: N, A, U, N=5, KA=2, KB=1 (all eigenvalues, no vectors)', function t() {
	const tc = n_a_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'no-vectors', 'all', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'dsbgvx: V, A, L, N=5, KA=2, KB=1 (lower, all eigenvalues + vectors)', function t() {
	const tc = v_a_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runDsbgvx( 'compute-vectors', 'all', 'lower', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: V, V, U, N=5, KA=2, KB=1 (value range [1.0, 2.5])', function t() {
	const tc = v_v_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'compute-vectors', 'value', 'upper', 5, 2, 1, AB, BB, 1.0, 2.5, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: V, I, U, N=5, KA=2, KB=1 (index range il=1, iu=3)', function t() {
	const tc = v_i_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 1, 3, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: N, V, L, N=5, KA=2, KB=1 (value range, lower, no vectors)', function t() {
	const tc = n_v_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runDsbgvx( 'no-vectors', 'value', 'lower', 5, 2, 1, AB, BB, 1.0, 2.5, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'dsbgvx: N, I, L, N=5, KA=2, KB=1 (single eigenvalue, index il=iu=2)', function t() {
	const tc = n_i_l_n5_ka2_kb1;
	const AB = bandALower5();
	const BB = bandBLower5();
	const r = runDsbgvx( 'no-vectors', 'index', 'lower', 5, 2, 1, AB, BB, 0, 0, 2, 2, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'dsbgvx: N=0 (quick return)', function t() {
	const AB = new Float64Array( 1 );
	const BB = new Float64Array( 1 );
	const r = runDsbgvx( 'no-vectors', 'all', 'upper', 0, 1, 0, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
});

test( 'dsbgvx: N=1, V, A (trivial)', function t() {
	const tc = n1_v_a;
	const AB = new Float64Array( [ 3.0 ] );
	const BB = new Float64Array( [ 2.0 ] );
	const r = runDsbgvx( 'compute-vectors', 'all', 'upper', 1, 0, 0, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: KA=KB=0, N=3 (diagonal matrices)', function t() {
	const tc = diag_n3;
	const AB = new Float64Array( [ 5, 6, 7 ] );
	const BB = new Float64Array( [ 2, 3, 4 ] );
	const r = runDsbgvx( 'no-vectors', 'all', 'upper', 3, 0, 0, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'dsbgvx: V, I, U, N=5, fast path (il=0, iu=N-1)', function t() {
	const tc = v_i_u_n5_fast;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 4, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: N, I, U, N=5, fast path (il=0, iu=N-1, no vectors)', function t() {
	const tc = n_i_u_n5_fast;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 4, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
});

test( 'dsbgvx: V, I, U, N=5, single eigenvalue (il=iu=0)', function t() {
	const tc = v_i_u_n5_single;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'compute-vectors', 'index', 'upper', 5, 2, 1, AB, BB, 0, 0, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assertIfail( r.IFAIL, tc );
});

test( 'dsbgvx: IFAIL is 0-based with -1 for none (reference fixture v_v_u_n5_ka2_kb1: IFAIL = 0 0 0 0)', function t() {
	const tc = v_v_u_n5_ka2_kb1;
	const AB = bandAUpper5();
	const BB = bandBUpper5();
	const r = runDsbgvx( 'compute-vectors', 'value', 'upper', 5, 2, 1, AB, BB, 1.0, 2.5, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.W, 1e-13, 'W' ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( r.Z, 0, 5 * r.M ), tc.Z, 1e-13, 'Z' ); // eslint-disable-line max-len
	assert.deepEqual( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ), tc.ifail.map( function toJs( v ) {
		return ( v === 0 ) ? -1 : v - 1;
	}), 'IFAIL' );
	assert.ok( Array.from( r.IFAIL ).slice( 0, tc.ifail.length ).every( function isNone( v ) {
		return v === -1;
	}), 'every eigenvector converged: IFAIL is -1 (reference 0)' );
});

test( 'base: M is 0 when dstebz rejects vl >= vu, even after a call that found eigenvalues', function t() {
	let r;

	// The first call finds all three eigenvalues (2-sqrt(2), 2, 2+sqrt(2)) through dstebz, leaving 3 in the module-level M array; the second passes vl >= vu, which dstebz rejects before storing M, so the driver must start from M = 0:
	r = run( -10.0, 10.0 );
	assert.equal( r.info, 0, 'info (valid range)' );
	assert.equal( r.M, 3, 'M (valid range)' );
	r = run( 1.0, 0.0 );
	assert.equal( r.info, 0, 'info (vl >= vu)' );
	assert.equal( r.M, 0, 'M (vl >= vu)' );

	function run( vl, vu ) {
		const m = new Int32Array( [ -1 ] );
		const AB = new Float64Array( [ 0, 2, 1, 2, 1, 2 ] );
		const BB = new Float64Array( [ 1, 1, 1 ] );
		const info = base( 'no-vectors', 'value', 'upper', 3, 1, 0, AB, 1, 2, 0, BB, 1, 1, 0, new Float64Array( 9 ), 1, 3, 0, vl, vu, 0, 0, 0, m, new Float64Array( 3 ), 1, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
		return {
			'info': info,
			'M': m[ 0 ]
		};
	}
});

// 0-based index range: validation and the full-range shortcut (ticket 0174) //

/**
* Returns an N-by-N symmetric band matrix (bandwidth 2) with tightly clustered eigenvalues (diagonal near 1, small off-diagonals), in lower band storage (`LDAB = 3`).
*
* @private
* @param {PositiveInteger} N - order
* @returns {Float64Array} band matrix
*/
function clusteredBandLower( N ) {
	const AB = new Float64Array( 3 * N );
	let j;
	let k;

	for ( j = 0; j < N; j++ ) {
		AB[ j * 3 ] = 1.0 + ( 1e-9 * j );
		for ( k = 1; k <= 2 && j + k < N; k++ ) {
			AB[ k + ( j * 3 ) ] = Math.sin( ( j + k + 1 ) * ( j + 3 ) ) * 1e-3;
		}
	}
	return AB;
}

/**
* Returns an N-by-N symmetric positive definite tridiagonal matrix (2 on the diagonal, 0.5 off it) in lower band storage (`LDBB = 2`).
*
* @private
* @param {PositiveInteger} N - order
* @returns {Float64Array} band matrix
*/
function spdBandLower( N ) {
	const BB = new Float64Array( 2 * N );
	let j;

	for ( j = 0; j < N; j++ ) {
		BB[ j * 2 ] = 2.0;
		if ( j + 1 < N ) {
			BB[ 1 + ( j * 2 ) ] = 0.5;
		}
	}
	return BB;
}

/**
* Expands a lower band matrix to a full symmetric column-major matrix.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} k - bandwidth
* @param {Float64Array} AB - band matrix (`LDAB = k+1`)
* @returns {Float64Array} full matrix
*/
function lowerBandToFull( N, k, AB ) {
	const A = new Float64Array( N * N );
	let i;
	let j;

	for ( j = 0; j < N; j++ ) {
		for ( i = j; i <= Math.min( N - 1, j + k ); i++ ) {
			A[ i + ( j * N ) ] = AB[ ( i - j ) + ( j * ( k + 1 ) ) ];
			A[ j + ( i * N ) ] = AB[ ( i - j ) + ( j * ( k + 1 ) ) ];
		}
	}
	return A;
}

/**
* Returns the largest residual `max |A*z_j - w_j*B*z_j|` over the first `M` eigenpairs, and asserts each eigenvector is B-normalized (`z^T*B*z = 1`).
*
* @private
* @param {Float64Array} A - full symmetric matrix (column-major)
* @param {Float64Array} B - full symmetric positive definite matrix (column-major)
* @param {Object} r - result of `runDsbgvx`
* @param {NonNegativeInteger} N - order
* @returns {number} largest residual
*/
function maxResidual( A, B, r, N ) {
	let worst = 0.0;
	let nrm;
	let bz;
	let s;
	let i;
	let j;
	let k;

	for ( j = 0; j < r.M; j++ ) {
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			s = 0.0;
			bz = 0.0;
			for ( k = 0; k < N; k++ ) {
				s += A[ i + ( k * N ) ] * r.Z[ k + ( j * N ) ];
				bz += B[ i + ( k * N ) ] * r.Z[ k + ( j * N ) ];
			}
			worst = Math.max( worst, Math.abs( s - ( r.w[ j ] * bz ) ) );
			nrm += r.Z[ i + ( j * N ) ] * bz;
		}
		assert.ok( Math.abs( nrm - 1.0 ) <= 1e-12, 'column ' + j + ' is B-normalized' );
	}
	return worst;
}

/**
* Runs dsbgvx (lower, KA=2, KB=1) on the clustered test pencil of order 12.
*
* @private
* @param {string} jobz - job type
* @param {string} range - range type
* @param {number} vl - lower value bound
* @param {number} vu - upper value bound
* @param {integer} il - lower index bound (0-based)
* @param {integer} iu - upper index bound (0-based)
* @returns {Object} results
*/
function runPencil( jobz, range, vl, vu, il, iu ) {
	return runDsbgvx( jobz, range, 'lower', 12, 2, 1, clusteredBandLower( 12 ), spdBandLower( 12 ), vl, vu, il, iu, 0 );
}

test( 'dsbgvx: index range bounds are 0-based (il in [0, N-1], iu in [il, N-1])', function t() {
	let r;

	assert.throws( function throws() {
		runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, -1, 4, 0 );
	}, /Twenty-first argument is invalid/ );
	assert.throws( function throws() {
		runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 5, 4, 0 );
	}, /Twenty-first argument is invalid/ );
	assert.throws( function throws() {
		runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 0, 5, 0 );
	}, /Twenty-second argument is invalid/ );
	assert.throws( function throws() {
		runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 3, 2, 0 );
	}, /Twenty-second argument is invalid/ );

	// The extreme valid ranges, against the all-eigenvalue fixture:
	r = runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 4, 4, 0 );
	assert.equal( r.info, 0, 'info (il = iu = N-1)' );
	assert.equal( r.M, 1, 'M (il = iu = N-1)' );
	assertClose( r.w[ 0 ], n_a_u_n5_ka2_kb1.W[ 4 ], 1e-13, 'largest eigenvalue' );
	r = runDsbgvx( 'no-vectors', 'index', 'upper', 5, 2, 1, bandAUpper5(), bandBUpper5(), 0, 0, 0, 0, 0 );
	assert.equal( r.info, 0, 'info (il = iu = 0)' );
	assert.equal( r.M, 1, 'M (il = iu = 0)' );
	assertClose( r.w[ 0 ], n_a_u_n5_ka2_kb1.W[ 0 ], 1e-13, 'smallest eigenvalue' );

	// N = 0 takes il = 0, iu = -1:
	r = runDsbgvx( 'compute-vectors', 'index', 'upper', 0, 0, 0, new Float64Array( 1 ), new Float64Array( 1 ), 0, 0, 0, -1, 0 );
	assert.equal( r.info, 0, 'info (N = 0)' );
	assert.equal( r.M, 0, 'M (N = 0)' );
});

test( 'dsbgvx: index range il=0, iu=N-1 takes the same path as range "all" (bitwise identical w and Z)', function t() {
	const N = 12;
	const all = runPencil( 'compute-vectors', 'all', 0, 0, 0, 0 );
	const full = runPencil( 'compute-vectors', 'index', 0, 0, 0, N - 1 );
	const bisect = runPencil( 'compute-vectors', 'value', 0.0, 2.0, 0, 0 );
	let i;

	assert.equal( all.info, 0, 'info (all)' );
	assert.equal( full.info, 0, 'info (index)' );
	assert.equal( full.M, N, 'M' );
	assert.deepEqual( Array.from( full.w ), Array.from( all.w ), 'w' );
	assert.deepEqual( Array.from( full.Z ), Array.from( all.Z ), 'Z' );

	// The bisection/inverse-iteration path gives the same spectrum but not the same bits, so the comparison above tells the paths apart:
	assert.equal( bisect.M, N, 'M (bisection)' );
	for ( i = 0; i < N; i++ ) {
		assertClose( bisect.w[ i ], all.w[ i ], 1e-12, 'w (bisection)[' + i + ']' );
	}
	assert.notDeepEqual( Array.from( bisect.w ), Array.from( all.w ), 'bisection differs in the last bits' );
});

test( 'dsbgvx: index ranges il=0, iu=N-2 and il=1, iu=N-1 compute N-1 eigenpairs by bisection', function t() {
	const N = 12;
	const A = lowerBandToFull( N, 2, clusteredBandLower( N ) );
	const B = lowerBandToFull( N, 1, spdBandLower( N ) );
	const all = runPencil( 'no-vectors', 'all', 0, 0, 0, 0 );
	const lo = runPencil( 'compute-vectors', 'index', 0, 0, 0, N - 2 );
	const hi = runPencil( 'compute-vectors', 'index', 0, 0, 1, N - 1 );
	let i;

	assert.equal( lo.info, 0, 'info (lo)' );
	assert.equal( hi.info, 0, 'info (hi)' );
	assert.equal( lo.M, N - 1, 'M (lo)' );
	assert.equal( hi.M, N - 1, 'M (hi)' );
	for ( i = 0; i < N - 1; i++ ) {
		assertClose( lo.w[ i ], all.w[ i ], 1e-12, 'w (lo)[' + i + ']' );
		assertClose( hi.w[ i ], all.w[ i + 1 ], 1e-12, 'w (hi)[' + i + ']' );
	}
	assert.ok( maxResidual( A, B, lo, N ) <= 1e-13, 'residual (lo)' );
	assert.ok( maxResidual( A, B, hi, N ) <= 1e-13, 'residual (hi)' );

	// Only N-1 columns of Z are written:
	assert.deepEqual( Array.from( lo.Z.slice( N * ( N - 1 ) ) ), new Array( N ).fill( 0.0 ), 'Z (lo) last column' );
	assert.deepEqual( Array.from( hi.Z.slice( N * ( N - 1 ) ) ), new Array( N ).fill( 0.0 ), 'Z (hi) last column' );
});
