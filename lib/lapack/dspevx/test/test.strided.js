/* eslint-disable no-restricted-syntax */
/* eslint-disable max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dspevx from './../lib/strided.js';
import base from './../lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';

// FIXTURES //

import dspevx_4x4_v_a_l from './fixtures/dspevx_4x4_v_a_l.json' with { type: 'json' };
import dspevx_4x4_v_a_u from './fixtures/dspevx_4x4_v_a_u.json' with { type: 'json' };
import dspevx_4x4_n_a_l from './fixtures/dspevx_4x4_n_a_l.json' with { type: 'json' };
import dspevx_4x4_v_v_l from './fixtures/dspevx_4x4_v_v_l.json' with { type: 'json' };
import dspevx_4x4_v_i_l from './fixtures/dspevx_4x4_v_i_l.json' with { type: 'json' };
import dspevx_4x4_n_v_u from './fixtures/dspevx_4x4_n_v_u.json' with { type: 'json' };
import dspevx_1x1_v_a from './fixtures/dspevx_1x1_v_a.json' with { type: 'json' };
import dspevx_1x1_v_v_excluded from './fixtures/dspevx_1x1_v_v_excluded.json' with { type: 'json' };
import dspevx_1x1_v_v_included from './fixtures/dspevx_1x1_v_v_included.json' with { type: 'json' };
import dspevx_1x1_n_i from './fixtures/dspevx_1x1_n_i.json' with { type: 'json' };
import dspevx_4x4_n_i_u_fast from './fixtures/dspevx_4x4_n_i_u_fast.json' with { type: 'json' };
import dspevx_4x4_v_i_u_fast from './fixtures/dspevx_4x4_v_i_u_fast.json' with { type: 'json' };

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

	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const relErr = Math.abs( actual - expected ) / denom;
	assert.ok( relErr <= tol, msg + ': got ' + actual );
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

	assert.equal( actual.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts a typed array slice to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @param {NonNegativeInteger} start - start index
* @param {NonNegativeInteger} end - end index
* @returns {Array} output array
*/
function toArray( arr, start, end ) {
	const out = [];
	let i;

	for ( i = start; i < end; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Expands a packed lower-triangular matrix to full column-major form.
*
* @private
* @param {Float64Array} AP - packed lower matrix
* @param {NonNegativeInteger} N - matrix order
* @returns {Float64Array} full column-major matrix
*/
function unpackLower( AP, N ) {
	const out = new Float64Array( N * N );
	let k = 0;
	let i, j;

	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			out[ i + (j * N) ] = AP[ k ];
			out[ j + (i * N) ] = AP[ k ];
			k += 1;
		}
	}
	return out;
}

/**
* Expands a packed upper-triangular matrix to full column-major form.
*
* @private
* @param {Float64Array} AP - packed upper matrix
* @param {NonNegativeInteger} N - matrix order
* @returns {Float64Array} full column-major matrix
*/
function unpackUpper( AP, N ) {
	const out = new Float64Array( N * N );
	let k = 0;
	let i, j;

	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			out[ i + (j * N) ] = AP[ k ];
			out[ j + (i * N) ] = AP[ k ];
			k += 1;
		}
	}
	return out;
}

/**
* Validates the eigendecomposition: A_v = lambda_v for each eigenpair.
*
* @private
* @param {Float64Array} Afull - full symmetric matrix (column-major)
* @param {Float64Array} Z - eigenvector matrix (column-major)
* @param {Float64Array} w - eigenvalues
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} M - number of eigenvalues
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function verifyEigenpairs( Afull, Z, w, N, M, tol, msg ) {
	let lhs, rhs, i, j, k;

	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			lhs = 0.0;
			for ( k = 0; k < N; k++ ) {
				lhs += Afull[ i + (k * N) ] * Z[ k + (j * N) ];
			}
			rhs = Z[ i + (j * N) ] * w[ j ];
			assertClose( lhs, rhs, tol, msg + '(' + i + ',' + j + ')' ); // eslint-disable-line max-len
		}
	}
}

/**
* Runs dspevx with standard workspace allocation.
*
* @private
* @param {string} jobz - job type
* @param {string} range - range type
* @param {string} uplo - triangle type
* @param {NonNegativeInteger} N - matrix order
* @param {Float64Array} AP - packed matrix
* @param {number} vl - lower value bound
* @param {number} vu - upper value bound
* @param {integer} il - lower index bound
* @param {integer} iu - upper index bound
* @param {number} abstol - convergence tolerance
* @returns {Object} result with info, M, w, Z, IFAIL
*/
function runDspevx( jobz, range, uplo, N, AP, vl, vu, il, iu, abstol ) {
	const m = new Int32Array( 1 );

	const WORK = new Float64Array( Math.max( 256, (8 * N) + 100 ) );
	const IWORK = new Int32Array( (5 * N) + 10 );
	const IFAIL = new Int32Array( N + 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );

	const info = dspevx( jobz, range, uplo, N, AP, 1, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': w,
		'Z': Z,
		'IFAIL': IFAIL
	};
}

/**
* Returns 4x4 packed lower matrix for the test matrix.
*
* @private
* @returns {Float64Array} packed lower matrix
*/
function packedLower4() {
	return new Float64Array([
		4,
		1,
		-2,
		0,
		3,
		0,
		1,
		5,
		-1,
		6
	]);
}

/**
* Returns 4x4 packed upper matrix for the test matrix.
*
* @private
* @returns {Float64Array} packed upper matrix
*/
function packedUpper4() {
	return new Float64Array([
		4,
		1,
		3,
		-2,
		0,
		5,
		0,
		1,
		-1,
		6
	]);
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

test( 'dspevx: V, A, L, 4x4', function t() {

	const tc = dspevx_4x4_v_a_l;
	const AP = packedLower4();
	const Afull = unpackLower( packedLower4(), 4 );
	const r = runDspevx( 'compute-vectors', 'all', 'lower', 4, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Afull, r.Z, r.w, 4, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: V, A, U, 4x4', function t() {

	const tc = dspevx_4x4_v_a_u;
	const AP = packedUpper4();
	const Afull = unpackUpper( packedUpper4(), 4 );
	const r = runDspevx( 'compute-vectors', 'all', 'upper', 4, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Afull, r.Z, r.w, 4, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: N, A, L, 4x4', function t() {

	const tc = dspevx_4x4_n_a_l;
	const AP = packedLower4();
	const r = runDspevx( 'no-vectors', 'all', 'lower', 4, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dspevx: V, V, L, 4x4 (value range)', function t() {

	const tc = dspevx_4x4_v_v_l;
	const AP = packedLower4();
	const Afull = unpackLower( packedLower4(), 4 );
	const r = runDspevx( 'compute-vectors', 'value', 'lower', 4, AP, 2.5, 5.5, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Afull, r.Z, r.w, 4, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: V, I, L, 4x4 (index range il=1, iu=2)', function t() {

	const tc = dspevx_4x4_v_i_l;
	const AP = packedLower4();
	const Afull = unpackLower( packedLower4(), 4 );
	const r = runDspevx( 'compute-vectors', 'index', 'lower', 4, AP, 0, 0, 1, 2, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Afull, r.Z, r.w, 4, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: N, V, U, 4x4 (value range)', function t() {

	const tc = dspevx_4x4_n_v_u;
	const AP = packedUpper4();
	const r = runDspevx( 'no-vectors', 'value', 'upper', 4, AP, 0, 4, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dspevx: N=1, V, A', function t() {

	const tc = dspevx_1x1_v_a;
	const AP = new Float64Array( [ 7.5 ] );
	const r = runDspevx( 'compute-vectors', 'all', 'lower', 1, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-14, 'w' );
	assertClose( r.Z[ 0 ], 1.0, 1e-14, 'Z[0]' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: N=0', function t() {

	const AP = new Float64Array( 1 );
	const r = runDspevx( 'compute-vectors', 'all', 'lower', 0, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
});

test( 'dspevx: N=1, V, V, excluded', function t() {

	const tc = dspevx_1x1_v_v_excluded;
	const AP = new Float64Array( [ 7.5 ] );
	const r = runDspevx( 'compute-vectors', 'value', 'lower', 1, AP, 0, 5, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: N=1, V, V, included', function t() {

	const tc = dspevx_1x1_v_v_included;
	const AP = new Float64Array( [ 7.5 ] );
	const r = runDspevx( 'compute-vectors', 'value', 'lower', 1, AP, 5, 10, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-14, 'w' );
	assertClose( r.Z[ 0 ], 1.0, 1e-14, 'Z[0]' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: N=1, N, I', function t() {

	const tc = dspevx_1x1_n_i;
	const AP = new Float64Array( [ 3.0 ] );
	const r = runDspevx( 'no-vectors', 'index', 'upper', 1, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-14, 'w' );
});

test( 'dspevx: N, I, U, fast path (il=0, iu=N-1)', function t() {

	const tc = dspevx_4x4_n_i_u_fast;
	const AP = packedUpper4();
	const r = runDspevx( 'no-vectors', 'index', 'upper', 4, AP, 0, 0, 0, 3, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dspevx: V, I, U, fast path (il=0, iu=N-1)', function t() {

	const tc = dspevx_4x4_v_i_u_fast;
	const AP = packedUpper4();
	const Afull = unpackUpper( packedUpper4(), 4 );
	const r = runDspevx( 'compute-vectors', 'index', 'upper', 4, AP, 0, 0, 0, 3, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Afull, r.Z, r.w, 4, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: V, A, L, scaled (tiny matrix)', function t() {
	let i;

	const scale = 1e-160;

	const APbase = packedLower4();
	const AP = new Float64Array( APbase.length );
	for ( i = 0; i < APbase.length; i++ ) {
		AP[ i ] = APbase[ i ] * scale;
	}
	const r = runDspevx( 'compute-vectors', 'all', 'lower', 4, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
	const tc = dspevx_4x4_v_a_l;
	for ( i = 0; i < 4; i++ ) {
		assertClose( r.w[ i ], tc.w[ i ] * scale, 1e-10, 'w[' + i + ']' );
	}
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: V, A, U, scaled (large matrix)', function t() {
	let i;

	const scale = 1e155;

	const APbase = packedUpper4();
	const AP = new Float64Array( APbase.length );
	for ( i = 0; i < APbase.length; i++ ) {
		AP[ i ] = APbase[ i ] * scale;
	}
	const r = runDspevx( 'compute-vectors', 'all', 'upper', 4, AP, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
	const tc = dspevx_4x4_v_a_u;
	for ( i = 0; i < 4; i++ ) {
		assertClose( r.w[ i ], tc.w[ i ] * scale, 1e-10, 'w[' + i + ']' );
	}
	assertIfail( r.IFAIL, tc );
});

test( 'dspevx: V, V, L, scaled (value range)', function t() {
	let i;

	const scale = 1e-160;

	const APbase = packedLower4();
	const AP = new Float64Array( APbase.length );
	for ( i = 0; i < APbase.length; i++ ) {
		AP[ i ] = APbase[ i ] * scale;
	}
	const r = runDspevx( 'compute-vectors', 'value', 'lower', 4, AP, 2.5*scale, 5.5*scale, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, 0 );
	assert.ok( r.M >= 1, 'should find at least one eigenvalue' );
});

// Ticket 0089 //

// Reference thresholds (data/lapack-3.12.1/SRC/dspevx.f): SAFMIN = DLAMCH( 'S' ) = 2^-1022 and EPS = DLAMCH( 'P' ) = 2^-52 give SMLNUM = 2^-970 and RMIN = SQRT( SMLNUM ) = 2^-485. With DLAMCH( 'E' ) = 2^-53 RMIN would be 2^-484.5. ( RMAX = MIN( SQRT( BIGNUM ), 1/SQRT( SQRT( SAFMIN ) ) ) = 2^255.5 does not depend on EPS. )
const RMIN_P = Math.pow( 2.0, -485 );

/**
* Runs dspevx on T = s * tridiag( 1, 2, 1 ) in upper packed storage, through a module whose scaling dependencies are spied on.
*
* @private
* @param {Function} mod - dspevx base implementation
* @param {number} s - scale of the matrix ( max|T| = 2s )
* @returns {Object} info and eigenvalues
*/
function run( mod, s ) {
	const AP = new Float64Array( [ 2.0 * s, s, 2.0 * s, 0.0, s, 2.0 * s ] );
	const m = new Int32Array( 1 );
	const w = new Float64Array( 3 );
	const info = mod( 'compute-vectors', 'all', 'upper', 3, AP, 1, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 50 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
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

test( 'dspevx: matrix norm between the DLAMCH(P) and DLAMCH(E) RMIN thresholds is not rescaled (ticket 0089)', async function t() {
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

test( 'dspevx: IFAIL is 0-based with -1 for none (reference fixture dspevx_4x4_v_v_l: IFAIL = 0)', function t() {

	const tc = dspevx_4x4_v_v_l;
	const AP = packedLower4();
	const Afull = unpackLower( packedLower4(), 4 );
	const r = runDspevx( 'compute-vectors', 'value', 'lower', 4, AP, 2.5, 5.5, 0, 0, 0 ); // eslint-disable-line max-len

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( toArray( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Afull, r.Z, r.w, 4, r.M, 1e-13, 'eigenpairs' );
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
	assert.equal( r.info, -5, 'info (vl >= vu)' );
	assert.equal( r.M, 0, 'M (vl >= vu)' );

	function run( vl, vu ) {
		const m = new Int32Array( [ -1 ] );
		const AP = new Float64Array( [ 2, 1, 0, 2, 1, 2 ] );
		const info = base( 'no-vectors', 'value', 'lower', 3, AP, 1, 0, vl, vu, 0, 0, 0, m, new Float64Array( 3 ), 1, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
		return {
			'info': info,
			'M': m[ 0 ]
		};
	}
});

// 0-based index range: validation and the full-range shortcut (ticket 0174) //

/**
* Returns an N-by-N symmetric matrix with tightly clustered eigenvalues (diagonal near 1, small off-diagonal) in lower packed storage.
*
* @private
* @param {PositiveInteger} N - matrix order
* @returns {Float64Array} packed lower matrix
*/
function clusteredLower( N ) {
	const out = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	let k = 0;
	let i;
	let j;

	for ( j = 0; j < N; j++ ) {
		for ( i = j; i < N; i++ ) {
			out[ k ] = ( i === j ) ? 1.0 + ( 1e-9 * i ) : Math.sin( ( i + 1 ) * ( j + 3 ) ) * 1e-3;
			k += 1;
		}
	}
	return out;
}

/**
* Returns the largest residual `max |A*z_j - w_j*z_j|` over the first `M` eigenpairs, and asserts each eigenvector has unit norm.
*
* @private
* @param {Float64Array} Afull - full symmetric matrix (column-major)
* @param {Object} r - result of `runDspevx`
* @param {NonNegativeInteger} N - matrix order
* @returns {number} largest residual
*/
function maxResidual( Afull, r, N ) {
	let worst = 0.0;
	let nrm;
	let s;
	let i;
	let j;
	let k;

	for ( j = 0; j < r.M; j++ ) {
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			s = -r.w[ j ] * r.Z[ i + ( j * N ) ];
			for ( k = 0; k < N; k++ ) {
				s += Afull[ i + ( k * N ) ] * r.Z[ k + ( j * N ) ];
			}
			worst = Math.max( worst, Math.abs( s ) );
			nrm += r.Z[ i + ( j * N ) ] * r.Z[ i + ( j * N ) ];
		}
		assert.ok( Math.abs( nrm - 1.0 ) <= 1e-12, 'column ' + j + ' has unit norm' );
	}
	return worst;
}

test( 'dspevx: index range bounds are 0-based (il in [0, N-1], iu in [il, N-1])', function t() {
	const AP = packedLower4();
	let r;

	assert.throws( function throws() {
		runDspevx( 'no-vectors', 'index', 'lower', 4, packedLower4(), 0, 0, -1, 3, 0 );
	}, /Tenth argument is invalid/ );
	assert.throws( function throws() {
		runDspevx( 'no-vectors', 'index', 'lower', 4, packedLower4(), 0, 0, 4, 3, 0 );
	}, /Tenth argument is invalid/ );
	assert.throws( function throws() {
		runDspevx( 'no-vectors', 'index', 'lower', 4, packedLower4(), 0, 0, 0, 4, 0 );
	}, /Eleventh argument is invalid/ );
	assert.throws( function throws() {
		runDspevx( 'no-vectors', 'index', 'lower', 4, packedLower4(), 0, 0, 2, 1, 0 );
	}, /Eleventh argument is invalid/ );

	// The extreme valid ranges:
	r = runDspevx( 'no-vectors', 'index', 'lower', 4, AP, 0, 0, 3, 3, 0 );
	assert.equal( r.info, 0, 'info (il = iu = N-1)' );
	assert.equal( r.M, 1, 'M (il = iu = N-1)' );
	assertClose( r.w[ 0 ], dspevx_4x4_v_a_l.w[ 3 ], 1e-13, 'largest eigenvalue' );
	r = runDspevx( 'no-vectors', 'index', 'lower', 4, packedLower4(), 0, 0, 0, 0, 0 );
	assert.equal( r.info, 0, 'info (il = iu = 0)' );
	assert.equal( r.M, 1, 'M (il = iu = 0)' );
	assertClose( r.w[ 0 ], dspevx_4x4_v_a_l.w[ 0 ], 1e-13, 'smallest eigenvalue' );

	// N = 0 takes il = 0, iu = -1:
	r = runDspevx( 'compute-vectors', 'index', 'lower', 0, new Float64Array( 1 ), 0, 0, 0, -1, 0 );
	assert.equal( r.info, 0, 'info (N = 0)' );
	assert.equal( r.M, 0, 'M (N = 0)' );
});

test( 'dspevx: index range il=0, iu=N-1 takes the same path as range "all" (bitwise identical w and Z)', function t() {
	const N = 12;
	const all = runDspevx( 'compute-vectors', 'all', 'lower', N, clusteredLower( N ), 0, 0, 0, 0, 0 );
	const full = runDspevx( 'compute-vectors', 'index', 'lower', N, clusteredLower( N ), 0, 0, 0, N - 1, 0 );
	const bisect = runDspevx( 'compute-vectors', 'value', 'lower', N, clusteredLower( N ), 0.0, 2.0, 0, 0, 0 );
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

test( 'dspevx: index ranges il=0, iu=N-2 and il=1, iu=N-1 compute N-1 eigenpairs by bisection', function t() {
	const N = 12;
	const Afull = unpackLower( clusteredLower( N ), N );
	const all = runDspevx( 'no-vectors', 'all', 'lower', N, clusteredLower( N ), 0, 0, 0, 0, 0 );
	const lo = runDspevx( 'compute-vectors', 'index', 'lower', N, clusteredLower( N ), 0, 0, 0, N - 2, 0 );
	const hi = runDspevx( 'compute-vectors', 'index', 'lower', N, clusteredLower( N ), 0, 0, 1, N - 1, 0 );
	let i;

	assert.equal( lo.info, 0, 'info (lo)' );
	assert.equal( hi.info, 0, 'info (hi)' );
	assert.equal( lo.M, N - 1, 'M (lo)' );
	assert.equal( hi.M, N - 1, 'M (hi)' );
	for ( i = 0; i < N - 1; i++ ) {
		assertClose( lo.w[ i ], all.w[ i ], 1e-12, 'w (lo)[' + i + ']' );
		assertClose( hi.w[ i ], all.w[ i + 1 ], 1e-12, 'w (hi)[' + i + ']' );
	}
	assert.ok( maxResidual( Afull, lo, N ) <= 1e-13, 'residual (lo)' );
	assert.ok( maxResidual( Afull, hi, N ) <= 1e-13, 'residual (hi)' );

	// Only N-1 columns of Z are written:
	assert.deepEqual( Array.from( lo.Z.slice( N * ( N - 1 ) ) ), new Array( N ).fill( 0.0 ), 'Z (lo) last column' );
	assert.deepEqual( Array.from( hi.Z.slice( N * ( N - 1 ) ) ), new Array( N ).fill( 0.0 ), 'Z (hi) last column' );
});
