/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zggev from '../lib/strided.js';

/**
* Allocates a complex workspace of the minimum size required by zggev.
*/
function makeWork( N ) {
	return new Complex128Array( Math.max( 1, 2 * N ) );
}

/**
* Allocates a real workspace of the minimum size required by zggev.
*/
function makeRWork( N ) {
	return new Float64Array( Math.max( 1, 8 * N ) );
}

// Load fixture

// FIXTURES //

import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };
import right_evec_3x3 from './fixtures/right_evec_3x3.json' with { type: 'json' };
import both_evec_3x3 from './fixtures/both_evec_3x3.json' with { type: 'json' };
import eig_only_3x3 from './fixtures/eig_only_3x3.json' with { type: 'json' };
import diagonal_2x2 from './fixtures/diagonal_2x2.json' with { type: 'json' };
import n_eq_1_noevec from './fixtures/n_eq_1_noevec.json' with { type: 'json' };
import left_evec_2x2 from './fixtures/left_evec_2x2.json' with { type: 'json' };
/**
* Assert that two floating-point numbers are close.
*/
function assertClose( actual, expected, tol, msg ) {
	if ( expected === 0.0 ) {
		assert.ok( Math.abs( actual ) <= tol, msg + ': expected 0, got ' + actual );
		return;
	}
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
}

/**
* Assert that two complex arrays are close, element by element.
* Operates on a Float64 view of the complex array.
*/
function assertComplexArrayClose( actual, offsetActual, expected, tol, msg ) {
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ offsetActual + i ], expected[ i ], tol, msg + '[' + i + ']' ); // eslint-disable-line max-len
	}
}

test( 'zggev: N=0 quick return', function t() {

	const ALPHA = new Complex128Array( 1 );
	const BETA = new Complex128Array( 1 );
	const VL = new Complex128Array( 1 );
	const VR = new Complex128Array( 1 );
	const A = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const info = zggev( 'no-vectors', 'no-vectors', 0, A, 1, 1, 0, B, 1, 1, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, makeWork( 0 ), 1, 0, makeRWork( 0 ), 1, 0);
	assert.strictEqual( info, 0 );
});

test( 'zggev: N=1 with eigenvectors', function t() {

	const tc = n_eq_1;
	const N = 1;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const VLv = reinterpret( VL, 0 );
	const VRv = reinterpret( VR, 0 );
	const tol = 1e-13;
	Av[ 0 ] = 3.0;
	Av[ 1 ] = 1.0;
	Bv[ 0 ] = 2.0;
	Bv[ 1 ] = 0.5;
	const info = zggev( 'compute-vectors', 'compute-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
	assertComplexArrayClose( VLv, 0, tc.VL, tol, 'VL' );
	assertComplexArrayClose( VRv, 0, tc.VR, tol, 'VR' );
});

test( 'zggev: 3x3 right eigenvectors only', function t() {

	const tc = right_evec_3x3;
	const N = 3;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const VRv = reinterpret( VR, 0 );
	const tol = 1e-12;
	Av[ 0 ] = 2.0;
	Av[ 1 ] = 1.0;
	Av[ 2 ] = 1.0;
	Av[ 3 ] = -1.0;
	Av[ 4 ] = 0.5;
	Av[ 5 ] = 0.5;
	Av[ 6 ] = 1.0;
	Av[ 7 ] = 0.5;
	Av[ 8 ] = 3.0;
	Av[ 9 ] = 0.0;
	Av[ 10 ] = 0.5;
	Av[ 11 ] = -0.5;
	Av[ 12 ] = 0.5;
	Av[ 13 ] = -0.5;
	Av[ 14 ] = 1.0;
	Av[ 15 ] = 1.0;
	Av[ 16 ] = 4.0;
	Av[ 17 ] = -1.0;
	Bv[ 0 ] = 3.0;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.5;
	Bv[ 3 ] = -0.5;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.5;
	Bv[ 6 ] = 1.0;
	Bv[ 7 ] = 0.5;
	Bv[ 8 ] = 2.0;
	Bv[ 9 ] = 1.0;
	Bv[ 10 ] = 0.5;
	Bv[ 11 ] = 0.0;
	Bv[ 12 ] = 0.5;
	Bv[ 13 ] = 0.5;
	Bv[ 14 ] = 1.0;
	Bv[ 15 ] = 0.0;
	Bv[ 16 ] = 1.0;
	Bv[ 17 ] = 0.5;
	const info = zggev( 'no-vectors', 'compute-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
	assertComplexArrayClose( VRv, 0, tc.VR_col1, tol, 'VR_col1' );
	assertComplexArrayClose( VRv, 2 * N, tc.VR_col2, tol, 'VR_col2' );
	assertComplexArrayClose( VRv, 4 * N, tc.VR_col3, tol, 'VR_col3' );
});

test( 'zggev: 3x3 both eigenvectors', function t() {

	const tc = both_evec_3x3;
	const N = 3;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const VLv = reinterpret( VL, 0 );
	const VRv = reinterpret( VR, 0 );
	const tol = 1e-12;
	Av[ 0 ] = 2.0;
	Av[ 1 ] = 1.0;
	Av[ 2 ] = 1.0;
	Av[ 3 ] = -1.0;
	Av[ 4 ] = 0.5;
	Av[ 5 ] = 0.5;
	Av[ 6 ] = 1.0;
	Av[ 7 ] = 0.5;
	Av[ 8 ] = 3.0;
	Av[ 9 ] = 0.0;
	Av[ 10 ] = 0.5;
	Av[ 11 ] = -0.5;
	Av[ 12 ] = 0.5;
	Av[ 13 ] = -0.5;
	Av[ 14 ] = 1.0;
	Av[ 15 ] = 1.0;
	Av[ 16 ] = 4.0;
	Av[ 17 ] = -1.0;
	Bv[ 0 ] = 3.0;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.5;
	Bv[ 3 ] = -0.5;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.5;
	Bv[ 6 ] = 1.0;
	Bv[ 7 ] = 0.5;
	Bv[ 8 ] = 2.0;
	Bv[ 9 ] = 1.0;
	Bv[ 10 ] = 0.5;
	Bv[ 11 ] = 0.0;
	Bv[ 12 ] = 0.5;
	Bv[ 13 ] = 0.5;
	Bv[ 14 ] = 1.0;
	Bv[ 15 ] = 0.0;
	Bv[ 16 ] = 1.0;
	Bv[ 17 ] = 0.5;
	const info = zggev( 'compute-vectors', 'compute-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
	assertComplexArrayClose( VLv, 0, tc.VL_col1, tol, 'VL_col1' );
	assertComplexArrayClose( VLv, 2 * N, tc.VL_col2, tol, 'VL_col2' );
	assertComplexArrayClose( VLv, 4 * N, tc.VL_col3, tol, 'VL_col3' );
	assertComplexArrayClose( VRv, 0, tc.VR_col1, tol, 'VR_col1' );
	assertComplexArrayClose( VRv, 2 * N, tc.VR_col2, tol, 'VR_col2' );
	assertComplexArrayClose( VRv, 4 * N, tc.VR_col3, tol, 'VR_col3' );
});

test( 'zggev: 3x3 eigenvalues only', function t() {

	const tc = eig_only_3x3;
	const N = 3;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const tol = 1e-12;
	Av[ 0 ] = 2.0;
	Av[ 1 ] = 1.0;
	Av[ 2 ] = 1.0;
	Av[ 3 ] = -1.0;
	Av[ 4 ] = 0.5;
	Av[ 5 ] = 0.5;
	Av[ 6 ] = 1.0;
	Av[ 7 ] = 0.5;
	Av[ 8 ] = 3.0;
	Av[ 9 ] = 0.0;
	Av[ 10 ] = 0.5;
	Av[ 11 ] = -0.5;
	Av[ 12 ] = 0.5;
	Av[ 13 ] = -0.5;
	Av[ 14 ] = 1.0;
	Av[ 15 ] = 1.0;
	Av[ 16 ] = 4.0;
	Av[ 17 ] = -1.0;
	Bv[ 0 ] = 3.0;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.5;
	Bv[ 3 ] = -0.5;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.5;
	Bv[ 6 ] = 1.0;
	Bv[ 7 ] = 0.5;
	Bv[ 8 ] = 2.0;
	Bv[ 9 ] = 1.0;
	Bv[ 10 ] = 0.5;
	Bv[ 11 ] = 0.0;
	Bv[ 12 ] = 0.5;
	Bv[ 13 ] = 0.5;
	Bv[ 14 ] = 1.0;
	Bv[ 15 ] = 0.0;
	Bv[ 16 ] = 1.0;
	Bv[ 17 ] = 0.5;
	const info = zggev( 'no-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
});

test( 'zggev: 2x2 diagonal', function t() {

	const tc = diagonal_2x2;
	const N = 2;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const VLv = reinterpret( VL, 0 );
	const VRv = reinterpret( VR, 0 );
	const tol = 1e-13;
	Av[ 0 ] = 4.0;
	Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0;
	Av[ 3 ] = 0.0;
	Av[ 4 ] = 0.0;
	Av[ 5 ] = 0.0;
	Av[ 6 ] = 6.0;
	Av[ 7 ] = 0.0;
	Bv[ 0 ] = 2.0;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.0;
	Bv[ 6 ] = 3.0;
	Bv[ 7 ] = 0.0;
	const info = zggev( 'compute-vectors', 'compute-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
	assertComplexArrayClose( VLv, 0, tc.VL_col1, tol, 'VL_col1' );
	assertComplexArrayClose( VLv, 2 * N, tc.VL_col2, tol, 'VL_col2' );
	assertComplexArrayClose( VRv, 0, tc.VR_col1, tol, 'VR_col1' );
	assertComplexArrayClose( VRv, 2 * N, tc.VR_col2, tol, 'VR_col2' );
});

test( 'zggev: N=1 no eigenvectors', function t() {

	const tc = n_eq_1_noevec;
	const N = 1;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const tol = 1e-13;
	Av[ 0 ] = 5.0;
	Av[ 1 ] = 2.0;
	Bv[ 0 ] = 1.0;
	Bv[ 1 ] = 0.0;
	const info = zggev( 'no-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
});

test( 'zggev: 2x2 left eigenvectors only', function t() {

	const tc = left_evec_2x2;
	const N = 2;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const VLv = reinterpret( VL, 0 );
	const tol = 1e-12;
	Av[ 0 ] = 1.0;
	Av[ 1 ] = 2.0;
	Av[ 2 ] = 0.5;
	Av[ 3 ] = 0.5;
	Av[ 4 ] = 3.0;
	Av[ 5 ] = -1.0;
	Av[ 6 ] = 4.0;
	Av[ 7 ] = 1.0;
	Bv[ 0 ] = 2.0;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 1.0;
	Bv[ 5 ] = 1.0;
	Bv[ 6 ] = 3.0;
	Bv[ 7 ] = -0.5;
	const info = zggev( 'compute-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, tc.info );
	assertComplexArrayClose( ALPHAv, 0, tc.alpha, tol, 'alpha' );
	assertComplexArrayClose( BETAv, 0, tc.beta, tol, 'beta' );
	assertComplexArrayClose( VLv, 0, tc.VL_col1, tol, 'VL_col1' );
	assertComplexArrayClose( VLv, 2 * N, tc.VL_col2, tol, 'VL_col2' );
});

test( 'zggev: small entries trigger anrm < smlnum scaling', function t() {

	const N = 2;
	const LDA = N;
	const scale = 1e-300;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const tol = 1e-10;
	Av[ 0 ] = 4.0 * scale;
	Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0;
	Av[ 3 ] = 0.0;
	Av[ 4 ] = 0.0;
	Av[ 5 ] = 0.0;
	Av[ 6 ] = 6.0 * scale;
	Av[ 7 ] = 0.0;
	Bv[ 0 ] = 2.0 * scale;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.0;
	Bv[ 6 ] = 3.0 * scale;
	Bv[ 7 ] = 0.0;
	const info = zggev( 'no-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, 0, 'info' );
	assertClose( ALPHAv[0] / BETAv[0], 2.0, tol, 'eigenvalue 0 ratio' );
	assertClose( ALPHAv[2] / BETAv[2], 2.0, tol, 'eigenvalue 1 ratio' );
});

test( 'zggev: large entries trigger anrm > bignum scaling', function t() {

	const N = 2;
	const LDA = N;
	const scale = 1e+300;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	const tol = 1e-10;
	Av[ 0 ] = 4.0 * scale;
	Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0;
	Av[ 3 ] = 0.0;
	Av[ 4 ] = 0.0;
	Av[ 5 ] = 0.0;
	Av[ 6 ] = 6.0 * scale;
	Av[ 7 ] = 0.0;
	Bv[ 0 ] = 2.0 * scale;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.0;
	Bv[ 6 ] = 3.0 * scale;
	Bv[ 7 ] = 0.0;
	const info = zggev( 'no-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, 0, 'info' );
	assertClose( ALPHAv[0] / BETAv[0], 2.0, tol, 'eigenvalue 0 ratio' );
	assertClose( ALPHAv[2] / BETAv[2], 2.0, tol, 'eigenvalue 1 ratio' );
});

test( 'zggev: small B entries trigger bnrm < smlnum scaling', function t() {

	const N = 2;
	const LDA = N;
	const scale = 1e-300;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	Av[ 0 ] = 4.0;
	Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0;
	Av[ 3 ] = 0.0;
	Av[ 4 ] = 0.0;
	Av[ 5 ] = 0.0;
	Av[ 6 ] = 6.0;
	Av[ 7 ] = 0.0;
	Bv[ 0 ] = 2.0 * scale;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.0;
	Bv[ 6 ] = 3.0 * scale;
	Bv[ 7 ] = 0.0;
	const info = zggev( 'no-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, 0, 'info' );
});

test( 'zggev: large B entries trigger bnrm > bignum scaling', function t() {

	const N = 2;
	const LDA = N;
	const scale = 1e+300;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	Av[ 0 ] = 4.0;
	Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0;
	Av[ 3 ] = 0.0;
	Av[ 4 ] = 0.0;
	Av[ 5 ] = 0.0;
	Av[ 6 ] = 6.0;
	Av[ 7 ] = 0.0;
	Bv[ 0 ] = 2.0 * scale;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.0;
	Bv[ 6 ] = 3.0 * scale;
	Bv[ 7 ] = 0.0;
	const info = zggev( 'no-vectors', 'no-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, 0, 'info' );
});

test( 'zggev: both A and B scaled (small A, large B) with eigenvectors', function t() { // eslint-disable-line max-len

	const N = 2;
	const LDA = N;
	const A = new Complex128Array( LDA * N );
	const B = new Complex128Array( LDA * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const ALPHAv = reinterpret( ALPHA, 0 );
	const BETAv = reinterpret( BETA, 0 );
	Av[ 0 ] = 1e-300;
	Av[ 1 ] = 0.0;
	Av[ 2 ] = 0.0;
	Av[ 3 ] = 0.0;
	Av[ 4 ] = 0.0;
	Av[ 5 ] = 0.0;
	Av[ 6 ] = 2e-300;
	Av[ 7 ] = 0.0;
	Bv[ 0 ] = 1e+300;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 0.0;
	Bv[ 3 ] = 0.0;
	Bv[ 4 ] = 0.0;
	Bv[ 5 ] = 0.0;
	Bv[ 6 ] = 1e+300;
	Bv[ 7 ] = 0.0;
	const info = zggev( 'compute-vectors', 'compute-vectors', N, A, 1, LDA, 0, B, 1, LDA, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0);
	assert.strictEqual( info, 0, 'info' );
	assert.ok( isFinite( ALPHAv[0] ), 'alpha[0] is finite' );
	assert.ok( isFinite( BETAv[0] ), 'beta[0] is finite' );
});

/**
* Fills a deterministic pseudo-random complex N-by-N pair.
*/
function randomPair( N, seed ) {
	const A = new Float64Array( 2 * N * N );
	const B = new Float64Array( 2 * N * N );
	let i;
	for ( i = 0; i < 2 * N * N; i++ ) {
		seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
		A[ i ] = ( seed / 2147483648 ) - 0.5;
		seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
		B[ i ] = ( seed / 2147483648 ) - 0.5;
	}
	return [ A, B ];
}

test( 'zggev: N=40 (> NB=32) with the reference minimum WORK (2*N) gives the eigenvalues of an optimal WORK; one element less throws', function t() {
	const N = 40;
	const pair = randomPair( N, 777 );
	const runs = [ 2 * N, N + ( N * 32 ) + 4160 ].map( function run( lwork ) {
		const ALPHA = new Complex128Array( N );
		const BETA = new Complex128Array( N );
		const info = zggev( 'compute-vectors', 'compute-vectors', N, new Complex128Array( pair[ 0 ] ), 1, N, 0, new Complex128Array( pair[ 1 ] ), 1, N, 0, ALPHA, 1, 0, BETA, 1, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( lwork ), 1, 0, makeRWork( N ), 1, 0 );
		return {
			'info': info,
			'alpha': reinterpret( ALPHA, 0 ),
			'beta': reinterpret( BETA, 0 )
		};
	});
	let br;
	let bi;
	let d;
	let k;
	assert.equal( runs[ 0 ].info, 0, 'info' );
	assert.equal( runs[ 1 ].info, 0, 'info' );
	for ( k = 0; k < N; k++ ) {
		// Compare the eigenvalues lambda = alpha / beta of the two runs:
		br = runs[ 1 ].beta[ 2 * k ];
		bi = runs[ 1 ].beta[ ( 2 * k ) + 1 ];
		d = Math.hypot( ( runs[ 0 ].alpha[ 2 * k ] * br ) - ( runs[ 0 ].alpha[ ( 2 * k ) + 1 ] * bi ) - ( ( runs[ 1 ].alpha[ 2 * k ] * runs[ 0 ].beta[ 2 * k ] ) - ( runs[ 1 ].alpha[ ( 2 * k ) + 1 ] * runs[ 0 ].beta[ ( 2 * k ) + 1 ] ) ), ( runs[ 0 ].alpha[ 2 * k ] * bi ) + ( runs[ 0 ].alpha[ ( 2 * k ) + 1 ] * br ) - ( ( runs[ 1 ].alpha[ 2 * k ] * runs[ 0 ].beta[ ( 2 * k ) + 1 ] ) + ( runs[ 1 ].alpha[ ( 2 * k ) + 1 ] * runs[ 0 ].beta[ 2 * k ] ) ) );
		assert.ok( d <= 1e-10, 'alpha0*beta1 = alpha1*beta0 at ' + k + ' (err=' + d + ')' );
	}
	assert.throws( function bad() {
		zggev( 'compute-vectors', 'compute-vectors', N, new Complex128Array( pair[ 0 ] ), 1, N, 0, new Complex128Array( pair[ 1 ] ), 1, N, 0, new Complex128Array( N ), 1, 0, new Complex128Array( N ), 1, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( ( 2 * N ) - 1 ), 1, 0, makeRWork( N ), 1, 0 );
	}, RangeError );
});


// PROPERTY HELPERS (balancing permutations) //

/**
* Returns a deterministic pseudo-random generator on [-0.5, 0.5).
*
* @private
* @param {integer} seed - seed
* @returns {Function} generator
*/
function lcg( seed ) {
	let s = seed;
	return function rand() {
		s = ( ( s * 1103515245 ) + 12345 ) % 2147483648;
		return ( s / 2147483648 ) - 0.5;
	};
}

/**
* Builds a column-major complex pair (A, B), as interleaved re/im Float64Arrays, that balancing permutes: row `ri` of both is zero off the diagonal and column `ci` of both is zero off the diagonal (a negative `ri` or `ci` omits that structure). Row 0 is scaled by 100 so that scaling balancing has work to do.
*
* @private
* @param {integer} N - order
* @param {integer} seed - seed
* @param {integer} ri - isolated row
* @param {integer} ci - isolated column
* @returns {Object} `{ A, B }` (interleaved, length `2*N*N`)
*/
function permutablePair( N, seed, ri, ci ) {
	const rand = lcg( seed );
	const A = new Float64Array( 2 * N * N );
	const B = new Float64Array( 2 * N * N );
	let s;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			s = ( ( i === 0 ) ? 100.0 : 1.0 );
			A[ 2 * ( i + ( j * N ) ) ] = rand() * s;
			A[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = rand() * s;
			B[ 2 * ( i + ( j * N ) ) ] = ( ( i === j ) ? 4.0 : 0.0 ) + rand();
			B[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = rand();
		}
	}
	for ( j = 0; j < N; j++ ) {
		if ( ri >= 0 && j !== ri ) {
			A[ 2 * ( ri + ( j * N ) ) ] = 0.0;
			A[ ( 2 * ( ri + ( j * N ) ) ) + 1 ] = 0.0;
			B[ 2 * ( ri + ( j * N ) ) ] = 0.0;
			B[ ( 2 * ( ri + ( j * N ) ) ) + 1 ] = 0.0;
		}
		if ( ci >= 0 && j !== ci ) {
			A[ 2 * ( j + ( ci * N ) ) ] = 0.0;
			A[ ( 2 * ( j + ( ci * N ) ) ) + 1 ] = 0.0;
			B[ 2 * ( j + ( ci * N ) ) ] = 0.0;
			B[ ( 2 * ( j + ( ci * N ) ) ) + 1 ] = 0.0;
		}
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Returns the one-norm (sum of moduli by column) of a column-major interleaved complex N-by-N matrix.
*
* @private
* @param {integer} N - order
* @param {Float64Array} M - interleaved matrix
* @returns {number} norm
*/
function cnorm1( N, M ) {
	let best = 0.0;
	let s;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < N; i++ ) {
			s += Math.hypot( M[ 2 * ( i + ( j * N ) ) ], M[ ( 2 * ( i + ( j * N ) ) ) + 1 ] );
		}
		best = Math.max( best, s );
	}
	return best;
}

/**
* Asserts the generalized eigen-residual of every right eigenvector (`beta*A*v - alpha*B*v = 0`) or left eigenvector (`u^H*(beta*A - alpha*B) = 0`, i.e. `(conj(beta)*A^H - conj(alpha)*B^H)*u = 0`), relative to the norms. All arrays are interleaved re/im.
*
* @private
* @param {integer} N - order
* @param {Float64Array} A - original A (column-major)
* @param {Float64Array} B - original B (column-major)
* @param {Float64Array} AL - alpha
* @param {Float64Array} BE - beta
* @param {Float64Array} V - eigenvectors (column-major)
* @param {boolean} left - whether `V` holds left eigenvectors
* @param {string} msg - message
*/
function assertResiduals( N, A, B, AL, BE, V, left, msg ) {
	const anrm = cnorm1( N, A );
	const bnrm = cnorm1( N, B );
	const sg = ( left ) ? -1.0 : 1.0;
	let vnrm;
	let res;
	let ar;
	let ai;
	let br;
	let bi;
	let rr;
	let ri;
	let cr;
	let ci;
	let xr;
	let xi;
	let yr;
	let yi;
	let vr;
	let vi;
	let ia;
	let i;
	let j;
	let k;
	for ( j = 0; j < N; j++ ) {
		ar = AL[ 2 * j ];
		ai = sg * AL[ ( 2 * j ) + 1 ];
		br = BE[ 2 * j ];
		bi = sg * BE[ ( 2 * j ) + 1 ];
		vnrm = 0.0;
		res = 0.0;
		for ( i = 0; i < N; i++ ) {
			rr = 0.0;
			ri = 0.0;
			for ( k = 0; k < N; k++ ) {
				ia = ( left ) ? 2 * ( k + ( i * N ) ) : 2 * ( i + ( k * N ) );
				xr = A[ ia ];
				xi = sg * A[ ia + 1 ];
				yr = B[ ia ];
				yi = sg * B[ ia + 1 ];

				// c = beta*a - alpha*b
				cr = ( ( br * xr ) - ( bi * xi ) ) - ( ( ar * yr ) - ( ai * yi ) );
				ci = ( ( br * xi ) + ( bi * xr ) ) - ( ( ar * yi ) + ( ai * yr ) );
				vr = V[ 2 * ( k + ( j * N ) ) ];
				vi = V[ ( 2 * ( k + ( j * N ) ) ) + 1 ];
				rr += ( cr * vr ) - ( ci * vi );
				ri += ( cr * vi ) + ( ci * vr );
			}
			res = Math.max( res, Math.hypot( rr, ri ) );
			vnrm = Math.max( vnrm, Math.hypot( V[ 2 * ( i + ( j * N ) ) ], V[ ( 2 * ( i + ( j * N ) ) ) + 1 ] ) );
		}
		assert.ok( vnrm > 0.0, msg + ': eigenvector ' + j + ' is zero' );
		assert.ok( res <= 1e-12 * N * vnrm * ( ( Math.hypot( br, bi ) * anrm ) + ( Math.hypot( ar, ai ) * bnrm ) ), msg + ': residual of eigenvector ' + j + ' is ' + res );
	}
}

test( 'zggev: a pair that balancing permutes (an isolated interior row and column) gives left and right eigenvectors satisfying the eigen-residual', function t() {
	const cases = [ [ 5, 7, 1, 3 ], [ 6, 11, 2, 1 ], [ 4, 3, 1, -1 ], [ 4, 5, -1, 2 ] ];
	let ALPHA;
	let BETA;
	let info;
	let VL;
	let VR;
	let N;
	let p;
	let c;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		c = cases[ i ];
		N = c[ 0 ];
		p = permutablePair( N, c[ 1 ], c[ 2 ], c[ 3 ] );
		ALPHA = new Complex128Array( N );
		BETA = new Complex128Array( N );
		VL = new Complex128Array( N * N );
		VR = new Complex128Array( N * N );
		info = zggev( 'compute-vectors', 'compute-vectors', N, new Complex128Array( p.A ), 1, N, 0, new Complex128Array( p.B ), 1, N, 0, ALPHA, 1, 0, BETA, 1, 0, VL, 1, N, 0, VR, 1, N, 0, makeWork( N ), 1, 0, makeRWork( N ), 1, 0 );
		assert.strictEqual( info, 0, 'info' );
		assertResiduals( N, p.A, p.B, reinterpret( ALPHA, 0 ), reinterpret( BETA, 0 ), reinterpret( VR, 0 ), false, 'case ' + i + ' VR' );
		assertResiduals( N, p.A, p.B, reinterpret( ALPHA, 0 ), reinterpret( BETA, 0 ), reinterpret( VL, 0 ), true, 'case ' + i + ' VL' );
	}
});
