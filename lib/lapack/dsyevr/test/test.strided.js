/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyevr from './../lib/strided.js';
import dscal from '../../../blas/dscal/lib/base.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import v_a_l from './fixtures/v_a_l.json' with { type: 'json' };
import v_a_u from './fixtures/v_a_u.json' with { type: 'json' };
import n_a_l from './fixtures/n_a_l.json' with { type: 'json' };
import v_v_l from './fixtures/v_v_l.json' with { type: 'json' };
import v_i_l from './fixtures/v_i_l.json' with { type: 'json' };
import n_v_u from './fixtures/n_v_u.json' with { type: 'json' };
import n_i_l from './fixtures/n_i_l.json' with { type: 'json' };
import n1_minwork from './fixtures/n1_minwork.json' with { type: 'json' };
import v_i_full_l from './fixtures/v_i_full_l.json' with { type: 'json' };
import v_a_n12_l from './fixtures/v_a_n12_l.json' with { type: 'json' };
import v_a_n12_u from './fixtures/v_a_n12_u.json' with { type: 'json' };
import v_a_n12_abstol_u from './fixtures/v_a_n12_abstol_u.json' with { type: 'json' };
import dstemr_fails from './fixtures/dstemr_fails.json' with { type: 'json' };
import graded_abstol_2neps from './fixtures/graded_abstol_2neps.json' with { type: 'json' };
import v_i_split from './fixtures/v_i_split.json' with { type: 'json' };
import dlamch from '../../dlamch/lib/base.js';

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
	assert.equal( actual.length, expected.length, msg + ': length mismatch (actual=' + actual.length + ', expected=' + expected.length + ')' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* 4x4 symmetric matrix (column-major flat):.
*   [10    1     0.5   0.25]
*   [1     8     0.5   0   ]
*   [0.5   0.5   12    1   ]
*   [0.25  0     1     6   ]
*
* Stored as lower triangle for 'lower', upper for 'upper'.
*/
function symMatrix4Lower() {
	// Full column-major, but only lower triangle matters for UPLO='L'
	return new Float64Array([
		10,
		1,
		0.5,
		0.25,
		1,
		8,
		0.5,
		0,
		0.5,
		0.5,
		12,
		1,
		0.25,
		0,
		1,
		6
	]);
}

/**
* SymMatrix4Upper.
*
* @private
* @returns {*} result
*/
function symMatrix4Upper() {
	// Full column-major, but only upper triangle matters for UPLO='U'
	return new Float64Array([
		10,
		1,
		0.5,
		0.25,
		1,
		8,
		0.5,
		0,
		0.5,
		0.5,
		12,
		1,
		0.25,
		0,
		1,
		6
	]);
}

/**
* Verify eigenvector property: A_v = lambda_v for each eigenpair.
* Aorig is N x N symmetric (Float64Array column-major), Z is N x M, w is eigenvalues.
*/
function verifyEigenpairs( Aorig, N, w, Z, M, tol, msg ) {
	let Avec, err, nrm, v, i, j, k;

	for ( k = 0; k < M; k++ ) {
		Avec = new Float64Array( N );
		v = new Float64Array( N );

		// Extract eigenvector k (column k of Z)
		for ( i = 0; i < N; i++ ) {
			v[ i ] = Z[ i + k * N ];
		}

		// Compute A*v
		for ( i = 0; i < N; i++ ) {
			Avec[ i ] = 0.0;
			for ( j = 0; j < N; j++ ) {
				Avec[ i ] += Aorig[ i + j * N ] * v[ j ];
			}
		}

		// Check ||A*v - lambda*v|| / (||v|| * |lambda|)
		err = 0.0;
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			err += ( Avec[ i ] - w[ k ] * v[ i ] ) * ( Avec[ i ] - w[ k ] * v[ i ] );
			nrm += v[ i ] * v[ i ];
		}
		err = Math.sqrt( err );
		nrm = Math.sqrt( nrm );
		assert.ok( err / ( nrm * ( ( w[ k ] === 0.0 ) ? 1.0 : Math.abs( w[ k ] ) ) ) < tol, msg + ': eigenpair ' + k + ' residual too large (' + err + ')' ); // eslint-disable-line max-len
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

/**
* Runs `dsyevr` with eigenvectors on a fixture case, with WORK of length `lw*N` and IWORK of the reference minimum length `10*N`.
*
* @private
* @param {Float64Array} A - input matrix (column-major, overwritten)
* @param {Object} tc - fixture case
* @param {string} range - `'all'` or `'index'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {integer} il - lower index (`'index'`)
* @param {integer} iu - upper index (`'index'`)
* @param {number} abstol - absolute tolerance
* @param {PositiveInteger} lw - WORK length per row (the reference's LWORK / N)
* @returns {Object} results
*/
function runAll( A, tc, range, uplo, il, iu, abstol, lw ) {
	const N = tc.N;
	const m = new Int32Array( 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N ).fill( -1 );
	const info = dsyevr( 'compute-vectors', range, uplo, N, A, 1, N, 0, 0.0, 0.0, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, new Float64Array( lw * N ), 1, 0, new Int32Array( 10 * N ), 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': Array.from( w.subarray( 0, m[ 0 ] ) ),
		'Z': Array.from( Z.subarray( 0, N * m[ 0 ] ) ),
		'ISUPPZ': Array.from( ISUPPZ.subarray( 0, 2 * m[ 0 ] ) )
	};
}

/**
* Asserts that the results match a fixture case bit for bit: `w`, `Z` (no sign normalization) and `ISUPPZ` (0-based: the reference's minus one).
*
* @private
* @param {Object} r - results of `runAll`
* @param {Object} tc - fixture case
*/
function assertMatchesFixture( r, tc ) {
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assert.deepStrictEqual( r.w, tc.w, 'w' );
	assert.deepStrictEqual( r.Z, tc.Z, 'Z' );
	assert.deepStrictEqual( r.ISUPPZ, tc.ISUPPZ.map( function oneBased( v ) {
		return v - 1;
	}), 'ISUPPZ' );
}

// TESTS //

test( 'dsyevr: V_A_L - compute all eigenvectors, lower (dstemr): w, Z and ISUPPZ match the reference bit for bit', function t() {
	assertMatchesFixture( runAll( symMatrix4Lower(), v_a_l, 'all', 'lower', 0, 0, 0.0, 26 ), v_a_l );
});

test( 'dsyevr: V_A_U - compute all eigenvectors, upper (dstemr): w, Z and ISUPPZ match the reference bit for bit', function t() {
	assertMatchesFixture( runAll( symMatrix4Upper(), v_a_u, 'all', 'upper', 0, 0, 0.0, 26 ), v_a_u );
});

test( 'dsyevr: N_A_L - eigenvalues only, all, lower', function t() {
	const m = new Int32Array( 1 );

	const tc = n_a_l;
	const N = tc.N;
	const A = symMatrix4Lower();
	const w = new Float64Array( N );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'no-vectors', 'all', 'lower', N, A, 1, N, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-12, 'eigenvalues' ); // eslint-disable-line max-len
});

test( 'dsyevr: V_V_L - value range, lower, compute vectors', function t() {
	const m = new Int32Array( 1 );

	const tc = v_v_l;
	const N = tc.N;
	const A = symMatrix4Lower();
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'compute-vectors', 'value', 'lower', N, A, 1, N, 0, 7.0, 11.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-12, 'eigenvalues' ); // eslint-disable-line max-len
	verifyEigenpairs( symMatrix4Lower(), N, w, Z, m[ 0 ], 1e-12, 'eigenpairs' );
});

test( 'dsyevr: V_I_L - index range, lower, compute vectors', function t() {
	const m = new Int32Array( 1 );

	const tc = v_i_l;
	const N = tc.N;
	const A = symMatrix4Lower();
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'compute-vectors', 'index', 'lower', N, A, 1, N, 0, 0.0, 0.0, 1, 2, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-12, 'eigenvalues' ); // eslint-disable-line max-len
	verifyEigenpairs( symMatrix4Lower(), N, w, Z, m[ 0 ], 1e-12, 'eigenpairs' );
});

test( 'dsyevr: N0 - N=0', function t() {
	const m = new Int32Array( 1 );

	const A = new Float64Array( 1 );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 1 );
	const WORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 1 );
	const info = dsyevr( 'compute-vectors', 'all', 'lower', 0, A, 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 0 );
});

test( 'dsyevr: N1 - N=1', function t() {
	const m = new Int32Array( 1 );

	const A = new Float64Array( [ 5.0 ] );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( [ -7, -7 ] ); // stale contents: both entries must be written
	const WORK = new Float64Array( 26 );
	const IWORK = new Int32Array( 10 );
	const info = dsyevr( 'compute-vectors', 'all', 'lower', 1, A, 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 1 );
	assertClose( w[ 0 ], 5.0, 1e-14, 'eigenvalue' );
	assertClose( Z[ 0 ], 1.0, 1e-14, 'eigenvector' );

	// 0-based support indices (the reference stores 1-based ISUPPZ = [ 1, 1 ]):
	assert.deepEqual( Array.from( ISUPPZ ), [ 0, 0 ] );
});

test( 'dsyevr: N1_minwork - N=1 accepts WORK and IWORK of length 1 (the LAPACK 3.12.1 minimum), and rejects length 0', function t() { // eslint-disable-line max-len
	const tc = n1_minwork;
	const m = new Int32Array( 1 );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 2 );
	assert.throws( function bad() {
		dsyevr( 'compute-vectors', 'all', 'upper', 1, new Float64Array( [ -3.0 ] ), 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 1 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
	assert.throws( function bad() {
		dsyevr( 'compute-vectors', 'all', 'upper', 1, new Float64Array( [ -3.0 ] ), 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 0 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
	const info = dsyevr( 'compute-vectors', 'all', 'upper', 1, new Float64Array( [ -3.0 ] ), 1, 1, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-14, 'w' );
	assertArrayClose( toArray( Z ), tc.Z, 1e-14, 'Z' );
});

test( 'dsyevr: N_V_U - eigenvalues only, value range, upper', function t() {
	const m = new Int32Array( 1 );

	const tc = n_v_u;
	const N = tc.N;
	const A = symMatrix4Upper();
	const w = new Float64Array( N );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'no-vectors', 'value', 'upper', N, A, 1, N, 0, 7.0, 11.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-12, 'eigenvalues' ); // eslint-disable-line max-len
});

test( 'dsyevr: N1_V_in_range - N=1 value range eigenvalue in range', function t() { // eslint-disable-line max-len
	const m = new Int32Array( 1 );

	const A = new Float64Array( [ 5.0 ] );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 2 );
	const WORK = new Float64Array( 26 );
	const IWORK = new Int32Array( 10 );
	const info = dsyevr( 'compute-vectors', 'value', 'lower', 1, A, 1, 1, 0, 4.0, 6.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 1 );
	assertClose( w[ 0 ], 5.0, 1e-14, 'eigenvalue' );
});

test( 'dsyevr: N1_V_out_range - N=1 value range eigenvalue out of range; Z(1,1) = 1 and ISUPPZ = [0, 0] anyway, as in the reference', function t() { // eslint-disable-line max-len
	const m = new Int32Array( 1 );

	const A = new Float64Array( [ 5.0 ] );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( [ -7, -7 ] );
	const WORK = new Float64Array( 26 );
	const IWORK = new Int32Array( 10 );
	const info = dsyevr( 'compute-vectors', 'value', 'lower', 1, A, 1, 1, 0, 6.0, 8.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 0, 'no eigenvalues in range' );
	assert.equal( Z[ 0 ], 1.0 );
	assert.deepEqual( Array.from( ISUPPZ ), [ 0, 0 ] );
});

test( 'dsyevr: tiny_matrix - scaling path for small norm', function t() {
	const m = new Int32Array( 1 );

	const tiny = 1e-170;
	const N = 4;
	const A = new Float64Array([
		10 * tiny,
		1 * tiny,
		0.5 * tiny,
		0.25 * tiny,
		1 * tiny,
		8 * tiny,
		0.5 * tiny,
		0,
		0.5 * tiny,
		0.5 * tiny,
		12 * tiny,
		1 * tiny,
		0.25 * tiny,
		0,
		1 * tiny,
		6 * tiny
	]);
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'compute-vectors', 'all', 'lower', N, A, 1, N, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], N, 'M' );
	assert.ok( w[ 0 ] > 0, 'smallest eigenvalue positive' );
});

test( 'dsyevr: tiny_matrix_upper - scaling path for small norm, upper', function t() { // eslint-disable-line max-len
	const m = new Int32Array( 1 );

	const tiny = 1e-170;
	const N = 4;
	const A = new Float64Array([
		10 * tiny,
		1 * tiny,
		0.5 * tiny,
		0.25 * tiny,
		1 * tiny,
		8 * tiny,
		0.5 * tiny,
		0,
		0.5 * tiny,
		0.5 * tiny,
		12 * tiny,
		1 * tiny,
		0.25 * tiny,
		0,
		1 * tiny,
		6 * tiny
	]);
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'compute-vectors', 'all', 'upper', N, A, 1, N, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], N, 'M' );
});

test( 'dsyevr: tiny_eigenvalues_only - scaling path with eigenvalues only, dsterf path', function t() { // eslint-disable-line max-len
	const m = new Int32Array( 1 );

	const tiny = 1e-170;
	const N = 4;
	const A = new Float64Array([
		10 * tiny,
		1 * tiny,
		0.5 * tiny,
		0.25 * tiny,
		1 * tiny,
		8 * tiny,
		0.5 * tiny,
		0,
		0.5 * tiny,
		0.5 * tiny,
		12 * tiny,
		1 * tiny,
		0.25 * tiny,
		0,
		1 * tiny,
		6 * tiny
	]);
	const w = new Float64Array( N );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'no-vectors', 'all', 'lower', N, A, 1, N, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], N, 'M' );
});

test( 'dsyevr: value_range_with_scaling - scaling + value range', function t() {
	const m = new Int32Array( 1 );

	const tiny = 1e-170;
	const N = 4;
	const A = new Float64Array([
		10 * tiny,
		1 * tiny,
		0.5 * tiny,
		0.25 * tiny,
		1 * tiny,
		8 * tiny,
		0.5 * tiny,
		0,
		0.5 * tiny,
		0.5 * tiny,
		12 * tiny,
		1 * tiny,
		0.25 * tiny,
		0,
		1 * tiny,
		6 * tiny
	]);
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'compute-vectors', 'value', 'lower', N, A, 1, N, 0, 7e-170, 11e-170, 0, 0, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.ok( m[ 0 ] >= 0, 'M should be non-negative' );
});

test( 'dsyevr: N_I_L - eigenvalues only, index range, lower', function t() {
	const m = new Int32Array( 1 );

	const tc = n_i_l;
	const N = tc.N;
	const A = symMatrix4Lower();
	const w = new Float64Array( N );
	const Z = new Float64Array( 1 );
	const ISUPPZ = new Int32Array( 2 * N );
	const WORK = new Float64Array( 26 * N );
	const IWORK = new Int32Array( 10 * N );
	const info = dsyevr( 'no-vectors', 'index', 'lower', N, A, 1, N, 0, 0.0, 0.0, 0, 1, 0.0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-12, 'eigenvalues' ); // eslint-disable-line max-len
});

// Ticket 0089 //

// Reference thresholds (data/lapack-3.12.1/SRC/dsyevr.f): SAFMIN = DLAMCH( 'S' ) = 2^-1022 and EPS = DLAMCH( 'P' ) = 2^-52 give SMLNUM = 2^-970 and RMIN = SQRT( SMLNUM ) = 2^-485. With DLAMCH( 'E' ) = 2^-53 RMIN would be 2^-484.5. ( RMAX = MIN( SQRT( BIGNUM ), 1/SQRT( SQRT( SAFMIN ) ) ) = 2^255.5 does not depend on EPS. )
const RMIN_P = Math.pow( 2.0, -485 );

/**
* Runs dsyevr on T = s * tridiag( 1, 2, 1 ) stored as a full 3x3 matrix (lower), through a module whose scaling dependencies are spied on.
*
* @private
* @param {Function} mod - dsyevr base implementation
* @param {number} s - scale of the matrix ( max|T| = 2s )
* @returns {Object} info and eigenvalues
*/
function run( mod, s ) {
	const A = new Float64Array( [ 2.0 * s, s, 0.0, s, 2.0 * s, s, 0.0, s, 2.0 * s ] );
	const m = new Int32Array( 1 );
	const w = new Float64Array( 3 );
	const info = mod( 'compute-vectors', 'all', 'lower', 3, A, 1, 3, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, new Float64Array( 9 ), 1, 3, 0, new Int32Array( 6 ), 1, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 50 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( m[ 0 ], 3, 'm' );
	return { 'info': info, 'w': w };
}

/**
* Asserts that `w` holds the eigenvalues of s * tridiag( 1, 2, 1 ), i.e. s * ( 2 - sqrt(2) ), 2s, s * ( 2 + sqrt(2) ).
*
* @private
* @param {Float64Array} w - computed eigenvalues
* @param {number} s - scale
* @param {string} msg - message
*/
function assertSpectrum( w, s, msg ) {
	const ref = [ s * ( 2.0 - Math.SQRT2 ), 2.0 * s, s * ( 2.0 + Math.SQRT2 ) ];
	let i;
	for ( i = 0; i < 3; i++ ) {
		assert.ok( Math.abs( w[ i ] - ref[ i ] ) <= 1e-13 * ref[ i ], msg + ': w[' + i + '] expected ' + ref[ i ] + ', got ' + w[ i ] ); // eslint-disable-line max-len
	}
}

test( 'dsyevr: matrix norm between the DLAMCH(P) and DLAMCH(E) RMIN thresholds is not rescaled (ticket 0089)', async function t() {
	const calls = [];
	const mod = ( await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../../blas/dscal/lib/base.js': function spyDscal() {
			calls.push( 'dscal' );
			return dscal.apply( null, arguments );
		}
	}) ).default;
	let out;
	let s;

	// Control: max|T| = 0.5 * RMIN_P is below both thresholds, so the matrix is rescaled.
	s = 0.25 * RMIN_P;
	out = run( mod, s );
	assert.equal( out.info, 0, 'info (control)' );
	assert.ok( calls.length > 0, 'rescaled (control)' );
	assertSpectrum( out.w, s, 'control' );

	// max|T| = 1.2 * RMIN_P lies in ( RMIN_P, RMIN_E ) = ( 1, 1.414 ) * RMIN_P: no rescaling.
	s = 0.6 * RMIN_P;
	calls.length = 0;
	out = run( mod, s );
	assert.equal( out.info, 0, 'info (below RMIN_E)' );
	assert.deepEqual( calls, [], 'not rescaled (below RMIN_E)' );
	assertSpectrum( out.w, s, 'below RMIN_E' );
});

test( 'dsyevr: IWORK shorter than the reference minimum max( 1, 10*N ) throws; at the minimum (poisoned, offset) the result is correct', function t() {
	const tc = v_v_l;
	const N = tc.N;
	const off = 2;
	const m = new Int32Array( 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N );
	let IWORK = new Int32Array( off + ( 10 * N ) - 1 );
	assert.throws( function bad() {
		dsyevr( 'compute-vectors', 'value', 'lower', N, symMatrix4Lower(), 1, N, 0, 7.0, 11.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, new Float64Array( 26 * N ), 1, 0, IWORK, 1, off ); // eslint-disable-line max-len
	}, RangeError );
	IWORK = new Int32Array( off + ( 10 * N ) ).fill( -999999 );
	const WORK = new Float64Array( 26 * N ).fill( NaN );
	const info = dsyevr( 'compute-vectors', 'value', 'lower', N, symMatrix4Lower(), 1, N, 0, 7.0, 11.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, IWORK, 1, off ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], tc.M );
	assertArrayClose( toArray( w.subarray( 0, m[ 0 ] ) ), tc.w, 1e-12, 'eigenvalues' ); // eslint-disable-line max-len
	verifyEigenpairs( symMatrix4Lower(), N, w, Z, m[ 0 ], 1e-12, 'eigenpairs' );
	assert.equal( IWORK[ 0 ], -999999, 'nothing written before the offset' );
});

test( 'dsyevr: V_I_full_L - range index with il = 0 and iu = N-1 (0-based) takes the dstemr path: w, Z and ISUPPZ match the reference bit for bit', function t() {
	assertMatchesFixture( runAll( symMatrix4Lower(), v_i_full_l, 'index', 'lower', 0, 3, 0.0, 26 ), v_i_full_l );
});

test( 'dsyevr: V_A_n12 - N = 12 with pairs of close eigenvalues (dstemr, TRYRAC), lower and upper: bit for bit', function t() {
	assertMatchesFixture( runAll( new Float64Array( v_a_n12_l.A_in ), v_a_n12_l, 'all', 'lower', 0, 0, 0.0, 26 ), v_a_n12_l );
	assertMatchesFixture( runAll( new Float64Array( v_a_n12_u.A_in ), v_a_n12_u, 'all', 'upper', 0, 0, 0.0, 26 ), v_a_n12_u );
});

test( 'dsyevr: V_A_n12_abstol_U - ABSTOL > 2*N*EPS clears TRYRAC (dstemr): bit for bit', function t() {
	assertMatchesFixture( runAll( new Float64Array( v_a_n12_abstol_u.A_in ), v_a_n12_abstol_u, 'all', 'upper', 0, 0, 1.0e-3, 26 ), v_a_n12_abstol_u ); // eslint-disable-line max-len
});

test( 'dsyevr: dstemr_fails - when dstemr fails (INFO = 22), dstebz, dstein and dormtr compute all eigenpairs (tridiagonal A, N = 48, LWORK = 26*N)', function t() {
	const tc = dstemr_fails;
	const r = runAll( new Float64Array( tc.A_in ), tc, 'all', 'lower', 0, 0, 0.0, 26 );
	if ( EXACT ) {
		// The ISUPPZ entries are those dstemr wrote before it failed.
		assertMatchesFixture( r, tc );
		return;
	}
	// dstein's dnrm2 keeps its own summation order (ticket 0133): rounding-level differences in Z.
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assert.deepStrictEqual( r.w, tc.w, 'w' );
	assertArrayClose( r.Z, tc.Z, 1e-12, 'Z' );
	assert.deepStrictEqual( r.ISUPPZ, tc.ISUPPZ.map( function oneBased( v ) {
		return v - 1;
	}), 'ISUPPZ' );
	verifyEigenpairs( new Float64Array( tc.A_in ), tc.N, new Float64Array( r.w ), r.Z, r.M, 1e-13, 'eigenpairs' );
});

test( 'dsyevr: graded_abstol_2neps - ABSTOL = 2*N*EPS exactly sets TRYRAC, so dstemr refines the eigenvalues of a graded tridiagonal A: bit for bit', function t() {
	const tc = graded_abstol_2neps;
	assertMatchesFixture( runAll( new Float64Array( tc.A_in ), tc, 'all', 'lower', 0, 0, 2.0 * tc.N * dlamch( 'precision' ), 26 ), tc ); // eslint-disable-line max-len
});

test( 'dsyevr: V_I_split - split tridiagonal A whose blocks\' eigenvalues interleave, range index: dstebz orders them by block for dstein', function t() {
	const tc = v_i_split;
	const r = runAll( new Float64Array( tc.A_in ), tc, 'index', 'upper', 1, 3, 0.0, 26 );
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assert.deepStrictEqual( r.w, tc.w, 'w' );
	if ( EXACT ) {
		assert.deepStrictEqual( r.Z, tc.Z, 'Z' );
		return;
	}
	// dstein's dnrm2 keeps its own summation order (ticket 0133).
	assertArrayClose( r.Z, tc.Z, 1e-13, 'Z' );
});

// 0-based il and iu (ticket 0174) //

/**
* Returns an N-by-N column-major symmetric matrix with distinct eigenvalues.
*
* @private
* @param {NonNegativeInteger} N - order
* @returns {Float64Array} matrix
*/
function decayMatrix( N ) {
	const A = new Float64Array( N * N );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ i + ( j * N ) ] = ( 1.0 / ( 1 + Math.abs( i - j ) ) ) + ( ( i === j ) ? 2.0 + ( 0.1 * i ) : 0.0 );
		}
	}
	return A;
}

/**
* Runs dsyevr (abstol = 0) on `decayMatrix( N )` with the given range.
*
* @private
* @param {string} jobz - job
* @param {string} range - range
* @param {NonNegativeInteger} N - order
* @param {integer} il - 0-based lower index
* @param {integer} iu - 0-based upper index
* @returns {Object} info, M, eigenvalues and eigenvectors
*/
function runRange( jobz, range, N, il, iu ) {
	const m = new Int32Array( 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );
	const info = dsyevr( jobz, range, 'lower', N, decayMatrix( N ), 1, N, 0, 0.0, 0.0, il, iu, 0.0, m, w, 1, 0, Z, 1, Math.max( 1, N ), 0, new Int32Array( 2 * N ), 1, 0, new Float64Array( 40 * Math.max( 1, N ) ), 1, 0, new Int32Array( 10 * Math.max( 1, N ) ), 1, 0 );
	return {
		'info': info,
		'M': m[ 0 ],
		'w': w,
		'Z': Z
	};
}

/**
* Asserts that `r` holds the eigenpairs `off`, ..., `off + r.M - 1` of `all` (eigenvectors up to sign).
*
* @private
* @param {Object} r - partial result
* @param {Object} all - range 'all' result
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} off - index of the first eigenpair
* @param {boolean} vectors - whether to compare eigenvectors
* @param {string} msg - message
*/
function assertSubset( r, all, N, off, vectors, msg ) {
	let s;
	let i;
	let j;
	for ( j = 0; j < r.M; j++ ) {
		assert.ok( Math.abs( r.w[ j ] - all.w[ j + off ] ) <= 1e-13 * ( ( all.w[ j + off ] === 0.0 ) ? 1.0 : Math.abs( all.w[ j + off ] ) ), msg + ': w[' + j + ']' );
		if ( !vectors ) {
			continue;
		}
		s = ( ( r.Z[ j * N ] < 0.0 ) === ( all.Z[ ( j + off ) * N ] < 0.0 ) ) ? 1.0 : -1.0;
		for ( i = 0; i < N; i++ ) {
			assert.ok( Math.abs( r.Z[ i + ( j * N ) ] - ( s * all.Z[ i + ( ( j + off ) * N ) ] ) ) <= 1e-12, msg + ': Z(' + i + ',' + j + ')' );
		}
	}
}

test( 'dsyevr: range index with il = 0 and iu = N-1 (0-based) takes the range all path (dsterf, or dstemr and dormtr): bit-identical to range all, unlike bisection', function t() {
	const jobs = [ 'no-vectors', 'compute-vectors' ];
	const N = 10;
	let full;
	let all;
	let k;
	for ( k = 0; k < jobs.length; k++ ) {
		all = runRange( jobs[ k ], 'all', N, 0, 0 );
		full = runRange( jobs[ k ], 'index', N, 0, N - 1 );
		assert.equal( full.info, 0, jobs[ k ] + ': info' );
		assert.equal( full.M, N, jobs[ k ] + ': M' );
		assert.deepStrictEqual( full.w, all.w, jobs[ k ] + ': w' );
		if ( k === 1 ) {
			assert.deepStrictEqual( full.Z, all.Z, jobs[ k ] + ': Z' );
		}
	}
});

test( 'dsyevr: range index with (il, iu) = (0, N-2) and (1, N-1) (0-based) returns the matching N-1 eigenpairs of range all', function t() {
	const jobs = [ 'no-vectors', 'compute-vectors' ];
	const N = 10;
	let all;
	let r;
	let k;
	for ( k = 0; k < jobs.length; k++ ) {
		all = runRange( jobs[ k ], 'all', N, 0, 0 );
		r = runRange( jobs[ k ], 'index', N, 0, N - 2 );
		assert.equal( r.info, 0, jobs[ k ] + ' (0, N-2): info' );
		assert.equal( r.M, N - 1, jobs[ k ] + ' (0, N-2): M' );
		assertSubset( r, all, N, 0, k === 1, jobs[ k ] + ' (0, N-2)' );
		r = runRange( jobs[ k ], 'index', N, 1, N - 1 );
		assert.equal( r.info, 0, jobs[ k ] + ' (1, N-1): info' );
		assert.equal( r.M, N - 1, jobs[ k ] + ' (1, N-1): M' );
		assertSubset( r, all, N, 1, k === 1, jobs[ k ] + ' (1, N-1)' );
		r = runRange( jobs[ k ], 'index', N, N - 1, N - 1 );
		assert.equal( r.M, 1, jobs[ k ] + ' (N-1, N-1): M' );
		assertSubset( r, all, N, N - 1, k === 1, jobs[ k ] + ' (N-1, N-1)' );
	}
});

test( 'dsyevr: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
	const N = 4;
	assert.throws( function bad() {
		runRange( 'no-vectors', 'index', N, -1, 2 );
	}, /Eleventh argument/, 'il = -1' );
	assert.throws( function bad() {
		runRange( 'no-vectors', 'index', N, N, N );
	}, /Eleventh argument/, 'il = N' );
	assert.throws( function bad() {
		runRange( 'no-vectors', 'index', N, 0, N );
	}, /Twelfth argument/, 'iu = N' );
	assert.throws( function bad() {
		runRange( 'no-vectors', 'index', N, 2, 1 );
	}, /Twelfth argument/, 'iu < il' );
	assert.equal( runRange( 'no-vectors', 'index', N, 2, 2 ).M, 1, 'il = iu' );
	assert.equal( runRange( 'no-vectors', 'index', N, 0, N - 1 ).M, N, 'il = 0, iu = N-1' );
	assert.equal( runRange( 'no-vectors', 'index', 0, 0, -1 ).info, 0, 'N = 0: il = 0, iu = -1' );
	assert.equal( runRange( 'no-vectors', 'index', 0, 0, -1 ).M, 0, 'N = 0: M' );
	assert.throws( function bad() {
		runRange( 'no-vectors', 'index', 0, -1, -1 );
	}, /Eleventh argument/, 'N = 0: il = -1' );
	assert.throws( function bad() {
		runRange( 'no-vectors', 'index', 0, 0, 0 );
	}, /Twelfth argument/, 'N = 0: iu = 0' );
});
