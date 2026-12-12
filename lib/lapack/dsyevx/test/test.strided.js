
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyevx from './../lib/strided.js';
import base from './../lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';

// FIXTURES //

import dsyevx_4x4_v_a_l from './fixtures/dsyevx_4x4_v_a_l.json' with { type: 'json' };
import dsyevx_4x4_v_a_u from './fixtures/dsyevx_4x4_v_a_u.json' with { type: 'json' };
import dsyevx_4x4_n_a_l from './fixtures/dsyevx_4x4_n_a_l.json' with { type: 'json' };
import dsyevx_4x4_v_v_l from './fixtures/dsyevx_4x4_v_v_l.json' with { type: 'json' };
import dsyevx_4x4_v_i_l from './fixtures/dsyevx_4x4_v_i_l.json' with { type: 'json' };
import dsyevx_4x4_n_v_u from './fixtures/dsyevx_4x4_n_v_u.json' with { type: 'json' };
import dsyevx_1x1_v_a from './fixtures/dsyevx_1x1_v_a.json' with { type: 'json' };
import dsyevx_1x1_v_v_excluded from './fixtures/dsyevx_1x1_v_v_excluded.json' with { type: 'json' };
import dsyevx_1x1_v_v_included from './fixtures/dsyevx_1x1_v_v_included.json' with { type: 'json' };
import dsyevx_1x1_n_i from './fixtures/dsyevx_1x1_n_i.json' with { type: 'json' };
import dsyevx_4x4_n_i_u_fast from './fixtures/dsyevx_4x4_n_i_u_fast.json' with { type: 'json' };
import dsyevx_4x4_v_i_u_fast from './fixtures/dsyevx_4x4_v_i_u_fast.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (actual=' + actual.length + ', expected=' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* 4x4 diagonally dominant symmetric matrix (column-major):
*   [ 4  1 -2  0 ]
*   [ 1  3  0  1 ]
*   [-2  0  5 -1 ]
*   [ 0  1 -1  6 ]
*/
function symMatrix4() {
	return new Float64Array([
		4, 1, -2, 0,
		1, 3, 0, 1,
		-2, 0, 5, -1,
		0, 1, -1, 6
	]);
}

/**
* Verify eigenvector property: A*v = lambda*v for each eigenpair.
* A is N x N (column-major), Z is N x M (column-major), w is eigenvalues.
*/
function verifyEigenpairs( Aorig, N, w, Z, M, tol, msg ) {
	let Av, v, i, j, k, err, nrm;

	for ( k = 0; k < M; k++ ) {
		Av = new Float64Array( N );
		v = new Float64Array( N );

		// Extract eigenvector k (column k of Z)
		for ( i = 0; i < N; i++ ) {
			v[ i ] = Z[ i + k * N ];
		}

		// Compute Av = A * v
		for ( i = 0; i < N; i++ ) {
			Av[ i ] = 0.0;
			for ( j = 0; j < N; j++ ) {
				Av[ i ] += Aorig[ i + j * N ] * v[ j ];
			}
		}

		// Check Av - lambda*v is small
		err = 0.0;
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			err += ( Av[ i ] - w[ k ] * v[ i ] ) * ( Av[ i ] - w[ k ] * v[ i ] );
			nrm += v[ i ] * v[ i ];
		}
		err = Math.sqrt( err );
		nrm = Math.sqrt( nrm );
		assert.ok( err / ( nrm * ( ( w[ k ] === 0.0 ) ? 1.0 : Math.abs( w[ k ] ) ) ) < tol, msg + ': eigenpair ' + k + ' residual too large (' + err + ')' );
	}
}

function runDsyevx( jobz, range, uplo, N, A, vl, vu, il, iu, abstol ) {
	const m = new Int32Array( 1 );
	const WORK = new Float64Array( Math.max( 256, 8 * N + 100 ) );
	const IWORK = new Int32Array( 5 * N + 10 );
	const IFAIL = new Int32Array( N + 1 );
	const w = new Float64Array( N );
	const Z = new Float64Array( N * N );

	const info = dsyevx( jobz, range, uplo, N, A, 1, N, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
	return { info: info, M: m[ 0 ], w: w, Z: Z, IFAIL: IFAIL };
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

test( 'dsyevx: V, A, L, 4x4', function t() {
	const tc = dsyevx_4x4_v_a_l;
	const Aorig = symMatrix4();
	const A = new Float64Array( Aorig );
	const r = runDsyevx( 'compute-vectors', 'all', 'lower', 4, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: V, A, U, 4x4', function t() {
	const tc = dsyevx_4x4_v_a_u;
	const Aorig = symMatrix4();
	const A = new Float64Array( Aorig );
	const r = runDsyevx( 'compute-vectors', 'all', 'upper', 4, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: N, A, L, 4x4', function t() {
	const tc = dsyevx_4x4_n_a_l;
	const A = symMatrix4();
	const r = runDsyevx( 'no-vectors', 'all', 'lower', 4, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dsyevx: V, V, L, 4x4 (value range [2.5, 5.5])', function t() {
	const tc = dsyevx_4x4_v_v_l;
	const Aorig = symMatrix4();
	const A = new Float64Array( Aorig );
	const r = runDsyevx( 'compute-vectors', 'value', 'lower', 4, A, 2.5, 5.5, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: V, I, L, 4x4 (0-based index range 1..2)', function t() {
	const tc = dsyevx_4x4_v_i_l;
	const Aorig = symMatrix4();
	const A = new Float64Array( Aorig );
	const r = runDsyevx( 'compute-vectors', 'index', 'lower', 4, A, 0, 0, 1, 2, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: N, V, U, 4x4 (value range [0, 4])', function t() {
	const tc = dsyevx_4x4_n_v_u;
	const A = symMatrix4();
	const r = runDsyevx( 'no-vectors', 'value', 'upper', 4, A, 0, 4, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dsyevx: N=1, V, A', function t() {
	const tc = dsyevx_1x1_v_a;
	const A = new Float64Array([ 7.5 ]);
	const r = runDsyevx( 'compute-vectors', 'all', 'lower', 1, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-14, 'w' );
	assertClose( r.Z[ 0 ], 1.0, 1e-14, 'Z[0]' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: N=0', function t() {
	const A = new Float64Array( 1 );
	const r = runDsyevx( 'compute-vectors', 'all', 'lower', 0, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
});

test( 'dsyevx: N=1, V, V, excluded', function t() {
	const tc = dsyevx_1x1_v_v_excluded;
	const A = new Float64Array([ 7.5 ]);
	const r = runDsyevx( 'compute-vectors', 'value', 'lower', 1, A, 0, 5, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: N=1, V, V, included', function t() {
	const tc = dsyevx_1x1_v_v_included;
	const A = new Float64Array([ 7.5 ]);
	const r = runDsyevx( 'compute-vectors', 'value', 'lower', 1, A, 5, 10, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-14, 'w' );
	assertClose( r.Z[ 0 ], 1.0, 1e-14, 'Z[0]' );
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: N=1, N, I', function t() {
	const tc = dsyevx_1x1_n_i;
	const A = new Float64Array([ 3.0 ]);
	const r = runDsyevx( 'no-vectors', 'index', 'upper', 1, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-14, 'w' );
});

test( 'dsyevx: N, I, U, fast path (il=0, iu=N-1)', function t() {
	const tc = dsyevx_4x4_n_i_u_fast;
	const A = symMatrix4();
	const r = runDsyevx( 'no-vectors', 'index', 'upper', 4, A, 0, 0, 0, 3, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
});

test( 'dsyevx: V, A, L, 4x4 - scaled (tiny matrix)', function t() {
	// Matrix with very small entries to trigger iscale=1 (anrm < rmin)
	const scale = 1e-160;
	const Aorig = symMatrix4();
	const A = new Float64Array( 16 );
	let i;
	for ( i = 0; i < 16; i++ ) {
		A[ i ] = Aorig[ i ] * scale;
	}
	const r = runDsyevx( 'compute-vectors', 'all', 'lower', 4, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
	// Eigenvalues should be scale * original eigenvalues
	const tc = dsyevx_4x4_v_a_l;
	for ( i = 0; i < 4; i++ ) {
		assertClose( r.w[ i ], tc.w[ i ] * scale, 1e-10, 'w[' + i + ']' );
	}
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: V, A, U, 4x4 - scaled (large matrix)', function t() {
	// Matrix with very large entries to trigger iscale=1 (anrm > rmax)
	const scale = 1e155;
	const Aorig = symMatrix4();
	const A = new Float64Array( 16 );
	let i;
	for ( i = 0; i < 16; i++ ) {
		A[ i ] = Aorig[ i ] * scale;
	}
	const r = runDsyevx( 'compute-vectors', 'all', 'upper', 4, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
	const tc = dsyevx_4x4_v_a_u;
	for ( i = 0; i < 4; i++ ) {
		assertClose( r.w[ i ], tc.w[ i ] * scale, 1e-10, 'w[' + i + ']' );
	}
	assertIfail( r.IFAIL, tc );
});

test( 'dsyevx: V, V, L, scaled (value range)', function t() {
	// Tiny matrix with value range to exercise iscale + valeig path
	const scale = 1e-160;
	const Aorig = symMatrix4();
	const A = new Float64Array( 16 );
	let i;
	for ( i = 0; i < 16; i++ ) {
		A[ i ] = Aorig[ i ] * scale;
	}
	const r = runDsyevx( 'compute-vectors', 'value', 'lower', 4, A, 2.5 * scale, 5.5 * scale, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.ok( r.M >= 1, 'should find at least one eigenvalue' );
});

test( 'dsyevx: V, I, U, fast path (il=0, iu=N-1)', function t() {
	const tc = dsyevx_4x4_v_i_u_fast;
	const Aorig = symMatrix4();
	const A = new Float64Array( Aorig );
	const r = runDsyevx( 'compute-vectors', 'index', 'upper', 4, A, 0, 0, 0, 3, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-13, 'eigenpairs' );
	assertIfail( r.IFAIL, tc );
});

// Ticket 0089 //

// Reference thresholds (data/lapack-3.12.1/SRC/dsyevx.f): SAFMIN = DLAMCH( 'S' ) = 2^-1022 and EPS = DLAMCH( 'P' ) = 2^-52 give SMLNUM = 2^-970 and RMIN = SQRT( SMLNUM ) = 2^-485. With DLAMCH( 'E' ) = 2^-53 RMIN would be 2^-484.5. ( RMAX = MIN( SQRT( BIGNUM ), 1/SQRT( SQRT( SAFMIN ) ) ) = 2^255.5 does not depend on EPS. )
const RMIN_P = Math.pow( 2.0, -485 );

/**
* Runs dsyevx on T = s * tridiag( 1, 2, 1 ) stored as a full 3x3 matrix (lower), through a module whose scaling dependencies are spied on.
*
* @private
* @param {Function} mod - dsyevx base implementation
* @param {number} s - scale of the matrix ( max|T| = 2s )
* @returns {Object} info and eigenvalues
*/
function run( mod, s ) {
	const A = new Float64Array( [ 2.0 * s, s, 0.0, s, 2.0 * s, s, 0.0, s, 2.0 * s ] );
	const m = new Int32Array( 1 );
	const w = new Float64Array( 3 );
	const info = mod( 'compute-vectors', 'all', 'lower', 3, A, 1, 3, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 50 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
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

test( 'dsyevx: matrix norm between the DLAMCH(P) and DLAMCH(E) RMIN thresholds is not rescaled (ticket 0089)', async function t() {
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

test( 'dsyevx: N=1 needs only the reference LWKMIN = 1 elements of WORK, and the declared 5*N of IWORK (ticket 0107)', function t() {
	const m = new Int32Array( 1 );
	const w = new Float64Array( 1 );
	const Z = new Float64Array( 1 );
	const IFAIL = new Int32Array( 1 );
	const info = dsyevx( 'compute-vectors', 'all', 'lower', 1, new Float64Array( [ 7.5 ] ), 1, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 5 ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 1 );
	assert.equal( w[ 0 ], 7.5 );
	assert.equal( Z[ 0 ], 1.0 );
	assert.throws( function bad() {
		dsyevx( 'compute-vectors', 'all', 'lower', 1, new Float64Array( [ 7.5 ] ), 1, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 5 ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
	assert.throws( function bad() {
		dsyevx( 'compute-vectors', 'all', 'lower', 1, new Float64Array( [ 7.5 ] ), 1, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 4 ), 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len
	}, /IWORK array must have at least 5 elements/ );
});

test( 'dsyevx: IWORK shorter than the declared 5*N throws when N > 1', function t() {
	const N = 4;
	assert.throws( function bad() {
		dsyevx( 'compute-vectors', 'all', 'lower', N, symMatrix4(), 1, N, 0, 0, 0, 0, 0, 0, new Int32Array( 1 ), new Float64Array( N ), 1, 0, new Float64Array( N * N ), 1, N, 0, new Float64Array( 8 * N ), 1, 0, new Int32Array( ( 5 * N ) - 1 ), 1, 0, new Int32Array( N ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dsyevx: IFAIL is 0-based with -1 for none (reference fixture dsyevx_4x4_v_v_l: IFAIL = 0)', function t() {
	const tc = dsyevx_4x4_v_v_l;
	const Aorig = symMatrix4();
	const A = new Float64Array( Aorig );
	const r = runDsyevx( 'compute-vectors', 'value', 'lower', 4, A, 2.5, 5.5, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-13, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-13, 'eigenpairs' );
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
		const A = new Float64Array( [ 2, 1, 0, 1, 2, 1, 0, 1, 2 ] );
		const info = base( 'no-vectors', 'value', 'lower', 3, A, 1, 3, 0, vl, vu, 0, 0, 0, m, new Float64Array( 3 ), 1, 0, new Float64Array( 9 ), 1, 3, 0, new Float64Array( 100 ), 1, 0, new Int32Array( 15 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
		return {
			'info': info,
			'M': m[ 0 ]
		};
	}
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
* Runs dsyevx (abstol = 0) on `decayMatrix( N )` with the given range.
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
	const info = dsyevx( jobz, range, 'lower', N, decayMatrix( N ), 1, N, 0, 0.0, 0.0, il, iu, 0.0, m, w, 1, 0, Z, 1, N, 0, new Float64Array( 100 * Math.max( 1, N ) ), 1, 0, new Int32Array( 5 * N ), 1, 0, new Int32Array( N ), 1, 0 );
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
		assertClose( r.w[ j ], all.w[ j + off ], 1e-13, msg + ': w[' + j + ']' );
		if ( !vectors ) {
			continue;
		}
		s = ( ( r.Z[ j * N ] < 0.0 ) === ( all.Z[ ( j + off ) * N ] < 0.0 ) ) ? 1.0 : -1.0;
		for ( i = 0; i < N; i++ ) {
			assert.ok( Math.abs( r.Z[ i + ( j * N ) ] - ( s * all.Z[ i + ( ( j + off ) * N ) ] ) ) <= 1e-12, msg + ': Z(' + i + ',' + j + ')' );
		}
	}
}

test( 'dsyevx: range index with il = 0 and iu = N-1 (0-based) takes the range all path (dsterf/dsteqr): bit-identical to range all, unlike bisection', function t() {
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

test( 'dsyevx: range index with (il, iu) = (0, N-2) and (1, N-1) (0-based) returns the matching N-1 eigenpairs of range all', function t() {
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

test( 'dsyevx: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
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
