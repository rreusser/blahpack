
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zheevr from './../lib/strided.js';
import zdscalReal from '../../../blas/zdscal/lib/base.js';
import { importWithDependencies } from '../../../../test/harness/constants.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import v_a_l from './fixtures/v_a_l.json' with { type: 'json' };
import v_a_u from './fixtures/v_a_u.json' with { type: 'json' };
import n_a_l from './fixtures/n_a_l.json' with { type: 'json' };
import v_v_l from './fixtures/v_v_l.json' with { type: 'json' };
import v_i_l from './fixtures/v_i_l.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import v_v_u from './fixtures/v_v_u.json' with { type: 'json' };
import imag_diag_scale from './fixtures/imag_diag_scale.json' with { type: 'json' };
import v_i_full_l from './fixtures/v_i_full_l.json' with { type: 'json' };
import v_a_n12_l from './fixtures/v_a_n12_l.json' with { type: 'json' };
import v_a_n12_u from './fixtures/v_a_n12_u.json' with { type: 'json' };
import v_a_n12_abstol_u from './fixtures/v_a_n12_abstol_u.json' with { type: 'json' };
import zstemr_fails from './fixtures/zstemr_fails.json' with { type: 'json' };
import graded_abstol_2neps from './fixtures/graded_abstol_2neps.json' with { type: 'json' };
import v_i_split from './fixtures/v_i_split.json' with { type: 'json' };
import dlamch from '../../dlamch/lib/base.js';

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
* 4x4 Hermitian matrix (column-major, interleaved re/im):
*   [10+0i   1+0.5i  0-1i   0.5+0i]
*   [1-0.5i  8+0i    0.5-0.5i  0-1i]
*   [0+1i    0.5+0.5i 12+0i  1+0.5i]
*   [0.5+0i  0+1i    1-0.5i  6+0i  ]
*/
function hermMatrix4() {
	return new Complex128Array([
		10, 0,    1, -0.5,   0, 1,     0.5, 0,
		1, 0.5,   8, 0,      0.5, 0.5, 0, 1,
		0, -1,    0.5, -0.5, 12, 0,    1, -0.5,
		0.5, 0,   0, -1,     1, 0.5,   6, 0
	]);
}

/**
* Verify eigenvector property: A*v = lambda*v for each eigenpair.
* A is N x N Hermitian (Complex128Array, column-major), Z is N x M complex, w is real eigenvalues.
* We use the interleaved Float64 view for element access.
*/
function verifyEigenpairs( Aorig, N, w, Z, M, tol, msg ) {
	let Avr, Avi, vr, vi, ar, ai, i, j, k, err, nrm;

	const Av = reinterpret( Aorig, 0 );
	const Zv = reinterpret( Z, 0 );

	for ( k = 0; k < M; k++ ) {
		Avr = new Float64Array( N );
		Avi = new Float64Array( N );
		vr = new Float64Array( N );
		vi = new Float64Array( N );

		// Extract eigenvector k (column k of Z)
		for ( i = 0; i < N; i++ ) {
			vr[ i ] = Zv[ ( i + k * N ) * 2 ];
			vi[ i ] = Zv[ ( i + k * N ) * 2 + 1 ];
		}

		// Compute A*v (complex matrix-vector multiply)
		for ( i = 0; i < N; i++ ) {
			Avr[ i ] = 0.0;
			Avi[ i ] = 0.0;
			for ( j = 0; j < N; j++ ) {
				ar = Av[ ( i + j * N ) * 2 ];
				ai = Av[ ( i + j * N ) * 2 + 1 ];
				// (ar + ai*i) * (vr + vi*i) = (ar*vr - ai*vi) + (ar*vi + ai*vr)*i
				Avr[ i ] += ar * vr[ j ] - ai * vi[ j ];
				Avi[ i ] += ar * vi[ j ] + ai * vr[ j ];
			}
		}

		// Check ||A*v - lambda*v|| / (||v|| * |lambda|) is small
		err = 0.0;
		nrm = 0.0;
		for ( i = 0; i < N; i++ ) {
			err += ( Avr[ i ] - w[ k ] * vr[ i ] ) * ( Avr[ i ] - w[ k ] * vr[ i ] );
			err += ( Avi[ i ] - w[ k ] * vi[ i ] ) * ( Avi[ i ] - w[ k ] * vi[ i ] );
			nrm += vr[ i ] * vr[ i ] + vi[ i ] * vi[ i ];
		}
		err = Math.sqrt( err );
		nrm = Math.sqrt( nrm );
		assert.ok( err / ( nrm * ( ( w[ k ] === 0.0 ) ? 1.0 : Math.abs( w[ k ] ) ) ) < tol, msg + ': eigenpair ' + k + ' residual too large (' + err + ')' );
	}
}

function runZheevr( jobz, range, uplo, N, A, vl, vu, il, iu, abstol ) {
	const m = new Int32Array( 1 );
	const WORK = new Complex128Array( Math.max( 256, 2 * N + 100 ) );
	const RWORK = new Float64Array( Math.max( 256, 24 * N + 100 ) );
	const IWORK = new Int32Array( Math.max( 256, 10 * N + 100 ) );
	const ISUPPZ = new Int32Array( 2 * N + 10 );
	const w = new Float64Array( N );
	const Z = new Complex128Array( N * Math.max( 1, N ) );

	const info = zheevr( jobz, range, uplo, N, A, 1, N, 0, vl, vu, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0 );
	return { info: info, M: m[ 0 ], w: w, Z: Z, ISUPPZ: ISUPPZ };
}

/**
* Runs `zheevr` with eigenvectors on a fixture case, with WORK, RWORK and IWORK of the given lengths (those the Fortran test passed).
*
* @private
* @param {Complex128Array} A - input matrix (column-major, overwritten)
* @param {Object} tc - fixture case
* @param {string} range - `'all'` or `'index'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {integer} il - lower index (`'index'`)
* @param {integer} iu - upper index (`'index'`)
* @param {number} abstol - absolute tolerance
* @param {Array<PositiveInteger>} lens - lengths of WORK, RWORK and IWORK
* @returns {Object} results
*/
function runAll( A, tc, range, uplo, il, iu, abstol, lens ) {
	const N = tc.N;
	const m = new Int32Array( 1 );
	const w = new Float64Array( N );
	const Z = new Complex128Array( N * N );
	const ISUPPZ = new Int32Array( 2 * N ).fill( -1 );
	const info = zheevr( 'compute-vectors', range, uplo, N, A, 1, N, 0, 0.0, 0.0, il, iu, abstol, m, w, 1, 0, Z, 1, N, 0, ISUPPZ, 1, 0, new Complex128Array( lens[ 0 ] ), 1, 0, new Float64Array( lens[ 1 ] ), 1, 0, new Int32Array( lens[ 2 ] ), 1, 0 ); // eslint-disable-line max-len
	return {
		'info': info,
		'M': m[ 0 ],
		'w': Array.from( w.subarray( 0, m[ 0 ] ) ),
		'Z': Array.from( reinterpret( Z, 0 ).subarray( 0, 2 * N * m[ 0 ] ) ),
		'ISUPPZ': Array.from( ISUPPZ.subarray( 0, 2 * m[ 0 ] ) )
	};
}

/**
* Asserts that doubles match a fixture: bit for bit in the reference-exact mode; by value otherwise (+0 equal to -0: the default mode's componentwise mixed real/complex arithmetic can flip the sign of a zero part, ticket 0152).
*
* @private
* @param {Array<number>} actual - actual values
* @param {Array<number>} expected - expected values
* @param {string} msg - assertion message
*/
function assertBits( actual, expected, msg ) {
	let i;
	if ( EXACT ) {
		assert.deepStrictEqual( actual, expected, msg );
		return;
	}
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( actual[ i ] === expected[ i ], msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Asserts that the results match a fixture case bit for bit: `w`, `Z` (no phase normalization) and `ISUPPZ` (0-based: the reference's minus one).
*
* @private
* @param {Object} r - results of `runAll`
* @param {Object} tc - fixture case
*/
function assertMatchesFixture( r, tc ) {
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assertBits( r.w, tc.w, 'w' );
	assertBits( r.Z, tc.Z, 'Z' );
	assert.deepStrictEqual( r.ISUPPZ, tc.ISUPPZ.map( function oneBased( v ) {
		return v - 1;
	}), 'ISUPPZ' );
}

/**
* Checks a case whose tridiagonal reduction goes through dznrm2 on vectors of more than two elements: bit for bit in the reference-exact mode; otherwise (dznrm2 keeps its own summation order, ticket 0133) the eigenvalues to rounding, the eigenpair residuals and the support.
*
* @private
* @param {Object} r - results of `runAll`
* @param {Object} tc - fixture case
*/
function assertMatchesFixtureNrm2( r, tc ) {
	if ( EXACT ) {
		assertMatchesFixture( r, tc );
		return;
	}
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assertArrayClose( r.w, tc.w, 1e-13, 'w' );
	assert.deepStrictEqual( r.ISUPPZ, tc.ISUPPZ.map( function oneBased( v ) {
		return v - 1;
	}), 'ISUPPZ' );
	verifyEigenpairs( new Complex128Array( tc.A_in ), tc.N, r.w, new Complex128Array( r.Z ), r.M, 1e-13, 'eigenpairs' );
}

// TESTS //

test( 'zheevr: JOBZ=V, RANGE=A, UPLO=L (zstemr): w, Z and ISUPPZ match the reference bit for bit', function t() {
	assertMatchesFixture( runAll( hermMatrix4(), v_a_l, 'all', 'lower', 0, 0, 0.0, [ 256, 256, 256 ] ), v_a_l );
});

test( 'zheevr: JOBZ=V, RANGE=A, UPLO=U (zstemr): w, Z and ISUPPZ match the reference bit for bit', function t() {
	assertMatchesFixture( runAll( hermMatrix4(), v_a_u, 'all', 'upper', 0, 0, 0.0, [ 256, 256, 256 ] ), v_a_u );
});

test( 'zheevr: JOBZ=N, RANGE=A, UPLO=L (eigenvalues only)', function t() {
	const tc = n_a_l;
	const A = hermMatrix4();
	const r = runZheevr( 'no-vectors', 'all', 'lower', 4, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
});

test( 'zheevr: JOBZ=V, RANGE=V, UPLO=L (value range [7, 11])', function t() {
	const tc = v_v_l;
	const Aorig = hermMatrix4();
	const A = new Complex128Array( reinterpret( Aorig, 0 ).slice() );
	const r = runZheevr( 'compute-vectors', 'value', 'lower', 4, A, 7.0, 11.0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-11, 'eigenpairs' );
});

test( 'zheevr: JOBZ=V, RANGE=I, UPLO=L (index 1..2, 0-based)', function t() {
	const tc = v_i_l;
	const Aorig = hermMatrix4();
	const A = new Complex128Array( reinterpret( Aorig, 0 ).slice() );
	const r = runZheevr( 'compute-vectors', 'index', 'lower', 4, A, 0, 0, 1, 2, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-11, 'eigenpairs' );
});

test( 'zheevr: N=0 quick return', function t() {
	const A = new Complex128Array( 1 );
	const r = runZheevr( 'compute-vectors', 'all', 'lower', 0, A, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
});

test( 'zheevr: N=1', function t() {
	const tc = n1;
	const A = new Complex128Array( [ 5.0, 0.0 ] );
	const r = runZheevr( 'compute-vectors', 'all', 'lower', 1, A, 0, 0, 0, 0, 0 );
	const Zv = reinterpret( r.Z, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertClose( r.w[ 0 ], 5.0, 1e-14, 'w[0]' );
	assertClose( Zv[ 0 ], 1.0, 1e-14, 'Z[0] real' );
	assertClose( Zv[ 1 ], 0.0, 1e-14, 'Z[0] imag' );
});

test( 'zheevr: N=1 writes 0-based ISUPPZ = [0, 0] (the reference\'s 1-based [1, 1]), with a stride and offset', function t() {
	const ISUPPZ = new Int32Array( [ -1, -1, -1, -1, -1 ] );
	const A = new Complex128Array( [ 5.0, 0.0 ] );
	const Z = new Complex128Array( 1 );
	const w = new Float64Array( 1 );
	const m = new Int32Array( 1 );
	let info = zheevr( 'compute-vectors', 'value', 'upper', 1, A, 1, 1, 0, 4.0, 6.0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 2, 1, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );

	assert.equal( info, 0 );
	assert.equal( m[ 0 ], 1 );
	assert.deepEqual( Array.from( ISUPPZ ), [ -1, 0, -1, 0, -1 ] );

	ISUPPZ.fill( -1 );
	info = zheevr( 'compute-vectors', 'index', 'lower', 1, A, 1, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	assert.equal( info, 0 );
	assert.deepEqual( Array.from( ISUPPZ.subarray( 0, 2 ) ), [ 0, 0 ] );
});

test( 'zheevr: N=1 valeig in range', function t() {
	const A = new Complex128Array( [ 5.0, 0.0 ] );
	const r = runZheevr( 'compute-vectors', 'value', 'lower', 1, A, 4.0, 6.0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 1 );
	assertClose( r.w[ 0 ], 5.0, 1e-14, 'w[0]' );
});

test( 'zheevr: N=1 valeig out of range still sets Z(1,1) = 1 and ISUPPZ = [0, 0] (the reference does whenever JOBZ = V)', function t() { // eslint-disable-line max-len
	const A = new Complex128Array( [ 5.0, 0.0 ] );
	const r = runZheevr( 'compute-vectors', 'value', 'lower', 1, A, 6.0, 8.0, 0, 0, 0 );
	const Zv = reinterpret( r.Z, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 0 );
	assert.equal( Zv[ 0 ], 1.0 );
	assert.equal( Zv[ 1 ], 0.0 );
	assert.equal( r.ISUPPZ[ 0 ], 0 );
	assert.equal( r.ISUPPZ[ 1 ], 0 );
});

test( 'zheevr: N=1 accepts one-element WORK, RWORK and IWORK (LAPACK 3.12.1 minimums: LWMIN = LRWMIN = LIWMIN = 1 for N <= 1)', function t() {
	const A = new Complex128Array( [ 5.0, 0.0 ] );
	const Z = new Complex128Array( 1 );
	const w = new Float64Array( 1 );
	const m = new Int32Array( 1 );
	const ISUPPZ = new Int32Array( 2 );
	const info = zheevr( 'compute-vectors', 'all', 'lower', 1, A, 1, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0 );
	const Zv = reinterpret( Z, 0 );

	assert.equal( info, n1.info );
	assert.equal( m[ 0 ], n1.M );
	assert.equal( w[ 0 ], n1.w[ 0 ] );
	assert.deepEqual( Array.from( Zv ), n1.Z );
	assert.deepEqual( Array.from( ISUPPZ ), [ 0, 0 ], 'ISUPPZ is 0-based (S12)' );
});

test( 'zheevr: N=2 still requires the 3.12.1 minimums 2*N, 24*N, 10*N', function t() {
	const A = new Complex128Array( [ 2.0, 0.0, 1.0, 0.0, 1.0, 0.0, 2.0, 0.0 ] );
	const Z = new Complex128Array( 4 );
	const ISUPPZ = new Int32Array( 4 );
	const w = new Float64Array( 2 );
	const m = new Int32Array( 1 );
	assert.throws( function f() {
		zheevr( 'compute-vectors', 'all', 'lower', 2, A, 1, 2, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 2, 0, ISUPPZ, 1, 0, new Complex128Array( 3 ), 1, 0, new Float64Array( 48 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	assert.throws( function f() {
		zheevr( 'compute-vectors', 'all', 'lower', 2, A, 1, 2, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 2, 0, ISUPPZ, 1, 0, new Complex128Array( 4 ), 1, 0, new Float64Array( 47 ), 1, 0, new Int32Array( 20 ), 1, 0 );
	}, RangeError );
	assert.throws( function f() {
		zheevr( 'compute-vectors', 'all', 'lower', 2, A, 1, 2, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, 2, 0, ISUPPZ, 1, 0, new Complex128Array( 4 ), 1, 0, new Float64Array( 48 ), 1, 0, new Int32Array( 19 ), 1, 0 );
	}, RangeError );
});

test( 'zheevr: tiny matrix triggers upscaling', function t() {
	const tiny = 1e-170;
	const Aorig = hermMatrix4();
	const Av = reinterpret( Aorig, 0 );
	// Scale all elements by tiny
	let i;
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] *= tiny;
	}
	const r = runZheevr( 'compute-vectors', 'all', 'lower', 4, Aorig, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
});

test( 'zheevr: tiny matrix eigenvalues only (dsterf path with scaling)', function t() {
	const tiny = 1e-170;
	const Aorig = hermMatrix4();
	const Av = reinterpret( Aorig, 0 );
	let i;
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] *= tiny;
	}
	const r = runZheevr( 'no-vectors', 'all', 'lower', 4, Aorig, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
});

test( 'zheevr: tiny matrix upper with scaling', function t() {
	const tiny = 1e-170;
	const Aorig = hermMatrix4();
	const Av = reinterpret( Aorig, 0 );
	let i;
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] *= tiny;
	}
	const r = runZheevr( 'compute-vectors', 'all', 'upper', 4, Aorig, 0, 0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.equal( r.M, 4 );
});

test( 'zheevr: value range with scaling', function t() {
	const tiny = 1e-170;
	const Aorig = hermMatrix4();
	const Av = reinterpret( Aorig, 0 );
	let i;
	for ( i = 0; i < Av.length; i++ ) {
		Av[ i ] *= tiny;
	}
	const r = runZheevr( 'compute-vectors', 'value', 'lower', 4, Aorig, 7e-170, 11e-170, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.ok( r.M >= 0, 'M should be non-negative' );
});

test( 'zheevr: JOBZ=N, RANGE=V, UPLO=U', function t() {
	const Aorig = hermMatrix4();
	const A = new Complex128Array( reinterpret( Aorig, 0 ).slice() );
	const r = runZheevr( 'no-vectors', 'value', 'upper', 4, A, 7.0, 11.0, 0, 0, 0 );

	assert.equal( r.info, 0 );
	assert.ok( r.M >= 0, 'M should be non-negative' );
});

test( 'zheevr: JOBZ=N, RANGE=I, UPLO=L', function t() {
	const Aorig = hermMatrix4();
	const A = new Complex128Array( reinterpret( Aorig, 0 ).slice() );
	const r = runZheevr( 'no-vectors', 'index', 'lower', 4, A, 0, 0, 0, 1, 0 );

	assert.equal( r.info, 0 );
	assert.ok( r.M >= 0, 'M should be non-negative' );
});

test( 'zheevr: JOBZ=V, RANGE=V, UPLO=U', function t() {
	const tc = v_v_u;
	const Aorig = hermMatrix4();
	const A = new Complex128Array( reinterpret( Aorig, 0 ).slice() );
	const r = runZheevr( 'compute-vectors', 'value', 'upper', 4, A, 7.0, 11.0, 0, 0, 0 );

	assert.equal( r.info, tc.info );
	assert.equal( r.M, tc.M );
	assertArrayClose( Array.prototype.slice.call( r.w, 0, r.M ), tc.w, 1e-12, 'w' );
	verifyEigenpairs( Aorig, 4, r.w, r.Z, r.M, 1e-11, 'eigenpairs' );
});

// Reference thresholds (zheevr.f): EPS = DLAMCH('Precision') = 2^-52, SAFMIN = DLAMCH('Safe minimum') = 2^-1022, SMLNUM = SAFMIN/EPS = 2^-970, RMIN = sqrt(SMLNUM) = 2^-485. With DLAMCH('Epsilon') = 2^-53 it would be RMIN = 2^-484.5. (RMAX = min(sqrt(1/SMLNUM), 1/sqrt(sqrt(SAFMIN))) = 2^255.5 with either constant, so only RMIN distinguishes them.)
const RMIN_P = Math.pow( 2.0, -485 );
const RMIN_E = Math.pow( 2.0, -484.5 );

test( 'zheevr: rescales only when the max-norm is below RMIN built from DLAMCH(\'Precision\') (ticket 0089)', async function t() {
	const calls = [];
	const mod = await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), {
		'../../../blas/zdscal/lib/base.js': function recordingZdscal() {
			calls.push( arguments );
			return zdscalReal.apply( null, arguments );
		}
	});
	const m = new Int32Array( 1 );

	// [ max-norm, reference rescales? ]: between RMIN_P and RMIN_E the reference does not rescale; below RMIN_P it does.
	const cases = [
		[ 1.2 * RMIN_P, false ],
		[ 0.5 * RMIN_P, true ]
	];
	let info;
	let Av;
	let A;
	let w;
	let s;
	let k;
	let i;
	assert.ok( cases[ 0 ][ 0 ] < RMIN_E, 'boundary input' );
	for ( k = 0; k < cases.length; k++ ) {
		// A = s * [[2, i, 0], [-i, 2, 0], [0, 0, 5]] (lower triangle stored) has max-norm 5s and eigenvalues s, 3s, 5s.
		s = cases[ k ][ 0 ] / 5.0;
		A = new Complex128Array( 9 );
		Av = new Float64Array( A.buffer );
		Av[ 0 ] = 2.0 * s;
		Av[ 3 ] = -s;
		Av[ 8 ] = 2.0 * s;
		Av[ 16 ] = 5.0 * s;
		w = new Float64Array( 3 );
		calls.length = 0;
		info = mod.default( 'compute-vectors', 'all', 'lower', 3, A, 1, 3, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, new Complex128Array( 9 ), 1, 3, 0, new Int32Array( 6 ), 1, 0, new Complex128Array( 200 ), 1, 0, new Float64Array( 200 ), 1, 0, new Int32Array( 100 ), 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		assert.equal( m[ 0 ], 3, 'M' );
		assert.equal( calls.length > 0, cases[ k ][ 1 ], 'rescaled, anrm=' + cases[ k ][ 0 ] ); // eslint-disable-line max-len
		for ( i = 0; i < 3; i++ ) {
			assert.ok( Math.abs( ( w[ i ] / s ) - ( ( 2 * i ) + 1 ) ) <= 1e-13, 'w[' + i + '] = ' + ( w[ i ] / s ) + 's, anrm=' + cases[ k ][ 0 ] ); // eslint-disable-line max-len
		}
	}
});

test( 'zheevr: the scaling norm is ZLANSY, so an imaginary part on the diagonal counts toward it, as in the reference (ticket 0168)', function t() {
	// |A(1,1)| = |1e76 + 1e77i| ~ 1.005e77 is above RMAX (~8.2e76), so the reference scales A; with only
	// the real part (zlanhe) it would not, and the eigenvalues came out different in the last digits.
	const tc = imag_diag_scale;
	const A = new Complex128Array( [ 1e76, 1e77, 3e75, 1e75, 3e75, -1e75, 2e76, 0.0 ] );
	const w = new Float64Array( 2 );
	const Z = new Complex128Array( 4 );
	const m = new Int32Array( 1 );
	const ISUPPZ = new Int32Array( 4 );
	const info = zheevr( 'compute-vectors', 'all', 'lower', 2, A, 1, 2, 0, 0.0, 0.0, 0, 0, 0.0, m, w, 1, 0, Z, 1, 2, 0, ISUPPZ, 1, 0, new Complex128Array( 256 ), 1, 0, new Float64Array( 256 ), 1, 0, new Int32Array( 256 ), 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.equal( m[ 0 ], tc.M, 'M' );
	assert.deepStrictEqual( Array.from( w ), tc.w, 'w, bit for bit' );

	// The eigenvectors and their support come from zstemr, as in the reference:
	assertBits( Array.from( reinterpret( Z, 0 ) ), tc.Z, 'Z' );
	assert.deepStrictEqual( Array.from( ISUPPZ ), tc.ISUPPZ.map( function oneBased( v ) {
		return v - 1;
	}), 'ISUPPZ' );
});

test( 'zheevr: JOBZ=V, RANGE=I with il = 0 and iu = N-1 (0-based) takes the zstemr path: w, Z and ISUPPZ match the reference bit for bit', function t() {
	assertMatchesFixture( runAll( hermMatrix4(), v_i_full_l, 'index', 'lower', 0, 3, 0.0, [ 256, 256, 256 ] ), v_i_full_l ); // eslint-disable-line max-len
});

test( 'zheevr: N = 12 with pairs of close eigenvalues (zstemr, TRYRAC), lower and upper, LWORK = 2*N', function t() {
	assertMatchesFixtureNrm2( runAll( new Complex128Array( v_a_n12_l.A_in ), v_a_n12_l, 'all', 'lower', 0, 0, 0.0, [ 24, 288, 120 ] ), v_a_n12_l ); // eslint-disable-line max-len
	assertMatchesFixtureNrm2( runAll( new Complex128Array( v_a_n12_u.A_in ), v_a_n12_u, 'all', 'upper', 0, 0, 0.0, [ 24, 288, 120 ] ), v_a_n12_u ); // eslint-disable-line max-len
});

test( 'zheevr: N = 12, ABSTOL > 2*N*EPS clears TRYRAC (zstemr)', function t() {
	assertMatchesFixtureNrm2( runAll( new Complex128Array( v_a_n12_abstol_u.A_in ), v_a_n12_abstol_u, 'all', 'upper', 0, 0, 1.0e-3, [ 24, 288, 120 ] ), v_a_n12_abstol_u ); // eslint-disable-line max-len
});

test( 'zheevr: when zstemr fails (INFO = 22), dstebz, zstein and zunmtr compute all eigenpairs (tridiagonal A, N = 48)', function t() {
	const tc = zstemr_fails;
	const r = runAll( new Complex128Array( tc.A_in ), tc, 'all', 'lower', 0, 0, 0.0, [ 96, 1152, 480 ] );
	if ( EXACT ) {
		// The ISUPPZ entries are those zstemr wrote before it failed.
		assertMatchesFixture( r, tc );
		return;
	}
	// zstein's dnrm2 keeps its own summation order (ticket 0133): rounding-level differences in Z.
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assertBits( r.w, tc.w, 'w' );
	assertArrayClose( r.Z, tc.Z, 1e-12, 'Z' );
	assert.deepStrictEqual( r.ISUPPZ, tc.ISUPPZ.map( function oneBased( v ) {
		return v - 1;
	}), 'ISUPPZ' );
	verifyEigenpairs( new Complex128Array( tc.A_in ), tc.N, r.w, new Complex128Array( r.Z ), r.M, 1e-13, 'eigenpairs' );
});

test( 'zheevr: ABSTOL = 2*N*EPS exactly sets TRYRAC, so zstemr refines the eigenvalues of a graded tridiagonal A: bit for bit', function t() {
	const tc = graded_abstol_2neps;
	assertMatchesFixture( runAll( new Complex128Array( tc.A_in ), tc, 'all', 'lower', 0, 0, 2.0 * tc.N * dlamch( 'precision' ), [ 12, 144, 60 ] ), tc ); // eslint-disable-line max-len
});

test( 'zheevr: split tridiagonal A whose blocks\' eigenvalues interleave, range index: dstebz orders them by block for zstein', function t() {
	const tc = v_i_split;
	const r = runAll( new Complex128Array( tc.A_in ), tc, 'index', 'upper', 1, 3, 0.0, [ 10, 120, 50 ] );
	assert.equal( r.info, tc.info, 'info' );
	assert.equal( r.M, tc.M, 'M' );
	assertBits( r.w, tc.w, 'w' );
	if ( EXACT ) {
		assertBits( r.Z, tc.Z, 'Z' );
		return;
	}
	// zstein's dznrm2 keeps its own summation order (ticket 0133).
	assertArrayClose( r.Z, tc.Z, 1e-13, 'Z' );
});

/**
* Returns an 8-by-8 Hermitian matrix with a cluster of nearly equal eigenvalues.
*
* @private
* @returns {Complex128Array} matrix (column-major)
*/
function clustered8() {
	const N = 8;
	const A = new Complex128Array( N * N );
	const v = reinterpret( A, 0 );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			v[ 2 * ( i + ( j * N ) ) ] = ( 1.0 / ( 1 + Math.abs( i - j ) ) ) + ( ( i === j ) ? 2.0 + ( 1e-9 * i ) : 0.0 );
			v[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = 0.1 * ( i - j ) / ( 1 + Math.abs( i - j ) );
		}
	}
	return A;
}

test( 'zheevr: range index with il = 0, iu = N-1 (0-based) takes the same path as range all (bit-identical); partial index ranges select the matching subset', function t() {
	const N = 8;
	let all;
	let full;
	let bis;
	let lo;
	let hi;
	let jobz;
	let ji;
	let i;
	for ( ji = 0; ji < 2; ji++ ) {
		jobz = [ 'compute-vectors', 'no-vectors' ][ ji ];
		all = runZheevr( jobz, 'all', 'lower', N, clustered8(), 0.0, 0.0, 0, 0, 0.0 );
		full = runZheevr( jobz, 'index', 'lower', N, clustered8(), 0.0, 0.0, 0, N - 1, 0.0 );
		bis = runZheevr( jobz, 'value', 'lower', N, clustered8(), -100.0, 100.0, 0, 0, 0.0 );
		assert.equal( all.info, 0, jobz + ' all info' );
		assert.equal( full.info, 0, jobz + ' full info' );
		assert.equal( bis.M, N, jobz + ' bisection M' );
		assert.equal( full.M, N, jobz + ' full M' );
		assert.deepStrictEqual( full.w, all.w, jobz + ' full-index w equals range all' );
		assert.deepStrictEqual( reinterpret( full.Z, 0 ), reinterpret( all.Z, 0 ), jobz + ' full-index Z equals range all' );
		if ( jobz === 'compute-vectors' ) {
			assert.deepStrictEqual( full.ISUPPZ.subarray( 0, 2 * N ), all.ISUPPZ.subarray( 0, 2 * N ), 'full-index ISUPPZ equals range all' );
		}

		// The bisection path gives a different result in the last bits, so the equalities above discriminate the paths:
		assert.notDeepStrictEqual( ( jobz === 'compute-vectors' ) ? reinterpret( bis.Z, 0 ) : bis.w, ( jobz === 'compute-vectors' ) ? reinterpret( all.Z, 0 ) : all.w, jobz + ' bisection path differs' );

		lo = runZheevr( jobz, 'index', 'lower', N, clustered8(), 0.0, 0.0, 0, N - 2, 0.0 );
		hi = runZheevr( jobz, 'index', 'lower', N, clustered8(), 0.0, 0.0, 1, N - 1, 0.0 );
		assert.equal( lo.info, 0, jobz + ' lo info' );
		assert.equal( hi.info, 0, jobz + ' hi info' );
		assert.equal( lo.M, N - 1, jobz + ' lo M' );
		assert.equal( hi.M, N - 1, jobz + ' hi M' );
		for ( i = 0; i < N - 1; i++ ) {
			assert.ok( Math.abs( lo.w[ i ] - all.w[ i ] ) <= 1e-13, jobz + ' lo w[' + i + ']' );
			assert.ok( Math.abs( hi.w[ i ] - all.w[ i + 1 ] ) <= 1e-13, jobz + ' hi w[' + i + ']' );
		}
		if ( jobz === 'compute-vectors' ) {
			verifyEigenpairs( clustered8(), N, lo.w, lo.Z, lo.M, 1e-11, 'lo' );
			verifyEigenpairs( clustered8(), N, hi.w, hi.Z, hi.M, 1e-11, 'hi' );
		}
	}
});

test( 'zheevr: range index bounds are 0-based (0 <= il <= iu <= N-1; il = 0, iu = -1 for N = 0)', function t() {
	const N = 4;
	let r;
	assert.throws( function throws() {
		runZheevr( 'no-vectors', 'index', 'lower', N, hermMatrix4(), 0.0, 0.0, -1, 2, 0.0 );
	}, RangeError, 'il = -1' );
	assert.throws( function throws() {
		runZheevr( 'no-vectors', 'index', 'lower', N, hermMatrix4(), 0.0, 0.0, N, N, 0.0 );
	}, RangeError, 'il = N' );
	assert.throws( function throws() {
		runZheevr( 'no-vectors', 'index', 'lower', N, hermMatrix4(), 0.0, 0.0, 0, N, 0.0 );
	}, RangeError, 'iu = N' );
	assert.throws( function throws() {
		runZheevr( 'no-vectors', 'index', 'lower', N, hermMatrix4(), 0.0, 0.0, 2, 1, 0.0 );
	}, RangeError, 'iu < il' );
	r = runZheevr( 'no-vectors', 'index', 'lower', N, hermMatrix4(), 0.0, 0.0, N - 1, N - 1, 0.0 );
	assert.equal( r.info, 0, 'il = iu = N-1 info' );
	assert.equal( r.M, 1, 'il = iu = N-1 M' );
	r = runZheevr( 'no-vectors', 'index', 'lower', 0, new Complex128Array( 1 ), 0.0, 0.0, 0, -1, 0.0 );
	assert.equal( r.info, 0, 'N = 0 info' );
	assert.equal( r.M, 0, 'N = 0 M' );
});
