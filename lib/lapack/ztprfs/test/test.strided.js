// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ztpmv from '../../../blas/ztpmv/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import ztprfs from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_conj_trans from './fixtures/lower_conj_trans.json' with { type: 'json' };
import upper_unit_no_trans from './fixtures/upper_unit_no_trans.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import lower_unit_conj_trans from './fixtures/lower_unit_conj_trans.json' with { type: 'json' };
import upper_conj_trans from './fixtures/upper_conj_trans.json' with { type: 'json' };
import upper_unit_conj_trans from './fixtures/upper_unit_conj_trans.json' with { type: 'json' };
import lower_unit_no_trans from './fixtures/lower_unit_no_trans.json' with { type: 'json' };
import perturbed_upper_n_n from './fixtures/perturbed_upper_n_n.json' with { type: 'json' };
import perturbed_upper_c_u from './fixtures/perturbed_upper_c_u.json' with { type: 'json' };
import perturbed_lower_n_u from './fixtures/perturbed_lower_n_u.json' with { type: 'json' };
import perturbed_lower_c_n from './fixtures/perturbed_lower_c_n.json' with { type: 'json' };
import safe1_upper_n_n from './fixtures/safe1_upper_n_n.json' with { type: 'json' };

// FUNCTIONS //

/**
* Creates workspace arrays for ztprfs.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @returns {Object} workspace object with WORK and RWORK
*/
function createWorkspace( N ) {
	return {
		WORK: new Complex128Array( 2 * N ),
		RWORK: new Float64Array( N )
	};
}

/**
* Calls ztprfs with column-major packed layout and returns FERR, BERR, info.
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @param {string} trans - 'no-transpose' or 'conjugate-transpose'
* @param {string} diag - 'non-unit' or 'unit'
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Complex128Array} AP - packed triangular matrix
* @param {Complex128Array} B - right-hand side, col-major, N x nrhs
* @param {Complex128Array} X - solution, col-major, N x nrhs
* @returns {Object} { info, ferr, berr }
*/
function callZtprfs( uplo, trans, diag, N, nrhs, AP, B, X ) {
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const ws = createWorkspace( N );
	const info = ztprfs(
		uplo, trans, diag, N, nrhs,
		AP, 1, 0,
		B, 1, N, 0,
		X, 1, N, 0,
		FERR, 1, 0,
		BERR, 1, 0,
		ws.WORK, 1, 0,
		ws.RWORK, 1, 0
	);
	return { info: info, ferr: FERR, berr: BERR };
}

// TESTS //

test( 'ztprfs: upper_no_trans', function t() {
	const tc = upper_no_trans;
	const AP = new Complex128Array( [ 2, 1, 1, 0.5, 4, -1, 3, 2, 5, 0, 6, -0.5 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'upper', 'no-transpose', 'non-unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'upper', 'no-transpose', 'non-unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: lower_conj_trans', function t() {
	const tc = lower_conj_trans;
	const AP = new Complex128Array( [ 2, 1, 1, -0.5, 3, 2, 4, 1, 5, -1, 6, 0.5 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'lower', 'conjugate-transpose', 'non-unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'lower', 'conjugate-transpose', 'non-unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: upper_unit_no_trans', function t() {
	const tc = upper_unit_no_trans;
	const AP = new Complex128Array( [ 1, 0, 2, 1, 1, 0, 3, -0.5, 4, 1, 1, 0 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'upper', 'no-transpose', 'unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'upper', 'no-transpose', 'unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-11, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: lower_no_trans', function t() {
	const tc = lower_no_trans;
	const AP = new Complex128Array( [ 3, 1, 2, -0.5, 1, 2, 5, 0, 4, -1, 7, 0.5 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'lower', 'no-transpose', 'non-unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'lower', 'no-transpose', 'non-unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: multi_rhs', function t() {
	const tc = multi_rhs;
	const AP = new Complex128Array( [ 2, 1, 1, 0.5, 4, -1, 3, 2, 5, 0, 6, -0.5 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'upper', 'no-transpose', 'non-unit', 3, AP, 1, 0, B, 1, 0 );
	zcopy( 3, X, 1, 3, B, 1, 3 );
	ztpmv( 'upper', 'no-transpose', 'non-unit', 3, AP, 1, 0, B, 1, 3 );
	const result = callZtprfs( 'upper', 'no-transpose', 'non-unit', 3, 2, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr[0] should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.berr[ 1 ] < 1e-13, 'berr[1] should be small, got ' + result.berr[ 1 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr[0] should be small, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 1 ] < 1e-12, 'ferr[1] should be small, got ' + result.ferr[ 1 ] );
});

test( 'ztprfs: n_zero', function t() {
	const tc = n_zero;
	const AP = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 1 );
	const RWORK = new Float64Array( 1 );
	const info = ztprfs(
		'upper', 'no-transpose', 'non-unit', 0, 1,
		AP, 1, 0,
		B, 1, 1, 0,
		X, 1, 1, 0,
		FERR, 1, 0,
		BERR, 1, 0,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( FERR[ 0 ], 0.0 );
	assert.equal( BERR[ 0 ], 0.0 );
});

test( 'ztprfs: n_one', function t() {
	const tc = n_one;
	const AP = new Complex128Array( [ 5, 2 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 1, X, 1, 0, B, 1, 0 );
	ztpmv( 'upper', 'no-transpose', 'non-unit', 1, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'upper', 'no-transpose', 'non-unit', 1, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-13, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: lower_unit_conj_trans', function t() {
	const tc = lower_unit_conj_trans;
	const AP = new Complex128Array( [ 1, 0, 2, 1, 3, -0.5, 1, 0, 5, 0.5, 1, 0 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'lower', 'conjugate-transpose', 'unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'lower', 'conjugate-transpose', 'unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-11, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: upper_conj_trans', function t() {
	const tc = upper_conj_trans;
	const AP = new Complex128Array( [ 2, 1, 1, 0.5, 4, -1, 3, 2, 5, 0, 6, -0.5 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'upper', 'conjugate-transpose', 'non-unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'upper', 'conjugate-transpose', 'non-unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-12, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: upper_unit_conj_trans', function t() {
	const tc = upper_unit_conj_trans;
	const AP = new Complex128Array( [ 1, 0, 2, 1, 1, 0, 3, -0.5, 4, 1, 1, 0 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'upper', 'conjugate-transpose', 'unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'upper', 'conjugate-transpose', 'unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-11, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: lower_unit_no_trans', function t() {
	const tc = lower_unit_no_trans;
	const AP = new Complex128Array( [ 1, 0, 2, 1, 3, -0.5, 1, 0, 5, 0.5, 1, 0 ] );
	const X = new Complex128Array( tc.x );
	const B = new Complex128Array( tc.x.length );
	zcopy( 3, X, 1, 0, B, 1, 0 );
	ztpmv( 'lower', 'no-transpose', 'unit', 3, AP, 1, 0, B, 1, 0 );
	const result = callZtprfs( 'lower', 'no-transpose', 'unit', 3, 1, AP, B, X );
	assert.equal( result.info, tc.info );
	assert.ok( result.berr[ 0 ] < 1e-13, 'berr should be small, got ' + result.berr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-11, 'ferr should be small, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: FERR bounds the true forward error of a perturbed solution', function t() {
	var trueErr;
	var result;
	var AP;
	var B;
	var X;

	// A = [2+i 1 3; 0 4 5i; 0 0 6] packed upper, exact solution x = [1, 2, 3], B = A*x:
	AP = new Complex128Array( [ 2, 1, 1, 0, 4, 0, 3, 0, 0, 5, 6, 0 ] );
	B = new Complex128Array( [ 13, 1, 8, 15, 18, 0 ] );
	X = new Complex128Array( [ 1.001, 0, 2, 0, 3, 0 ] );
	trueErr = 0.001 / 3.0; // max|X - x| / max|X|
	result = callZtprfs( 'upper', 'no-transpose', 'non-unit', 3, 1, AP, B, X );
	assert.equal( result.info, 0 );
	assert.ok( result.ferr[ 0 ] >= trueErr, 'ferr should bound the true error, got ' + result.ferr[ 0 ] );
	assert.ok( result.ferr[ 0 ] < 1e-2, 'ferr should not be absurdly large, got ' + result.ferr[ 0 ] );
});

test( 'ztprfs: perturbed X and the SAFE1 branch (BERR and FERR match the reference)', function t() {
	const opts = {
		'upper': 'upper',
		'lower': 'lower',
		'n': 'no-transpose',
		't': 'transpose',
		'c': 'conjugate-transpose'
	};
	const cases = [ perturbed_upper_n_n, perturbed_upper_c_u, perturbed_lower_n_u, perturbed_lower_c_n, safe1_upper_n_n ];
	let parts;
	let res;
	let tc;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ];
		parts = tc.name.split( '_' );
		res = callZtprfs( opts[ parts[ 1 ] ], opts[ parts[ 2 ] ], ( parts[ 3 ] === 'u' ) ? 'unit' : 'non-unit', 5, 1, new Complex128Array( tc.ap ), new Complex128Array( tc.b ), new Complex128Array( tc.x ) );
		assert.equal( res.info, tc.info, tc.name );
		assert.ok( Math.abs( res.berr[ 0 ] - tc.berr[ 0 ] ) <= 1e-13 * tc.berr[ 0 ], tc.name + ' berr ' + res.berr[ 0 ] + ' vs ' + tc.berr[ 0 ] );
		assert.ok( Math.abs( res.ferr[ 0 ] - tc.ferr[ 0 ] ) <= 1e-13 * tc.ferr[ 0 ], tc.name + ' ferr ' + res.ferr[ 0 ] + ' vs ' + tc.ferr[ 0 ] );
	}
});

test( 'ztprfs: results do not depend on layout (stride 2, nonzero offsets, NaN in unused slots)', function t() {
	const fixtures = [ perturbed_upper_n_n, perturbed_upper_c_u, perturbed_lower_n_u, perturbed_lower_c_n, safe1_upper_n_n ];
	const transes = [ 'no-transpose', 'conjugate-transpose' ];
	const diags = [ 'non-unit', 'unit' ];
	const N = 5;
	const nrhs = 1;
	let FERR2;
	let BERR2;
	let FERR;
	let BERR;
	let APv2;
	let APv;
	let Bv2;
	let Xv2;
	let ws2;
	let AP2;
	let ws;
	let tc;
	let B2;
	let X2;
	let AP;
	let B;
	let X;
	let f;
	let a;
	let d;
	let i;
	let j;
	for ( f = 0; f < fixtures.length; f++ ) {
		tc = fixtures[ f ];
		for ( a = 0; a < transes.length; a++ ) {
			for ( d = 0; d < diags.length; d++ ) {
				// Unit layout:
				AP = new Complex128Array( tc.ap );
				B = new Complex128Array( tc.b );
				X = new Complex128Array( tc.x );
				FERR = new Float64Array( nrhs );
				BERR = new Float64Array( nrhs );
				ws = createWorkspace( N );
				ztprfs( tc.name.split( '_' )[ 1 ], transes[ a ], diags[ d ], N, nrhs, AP, 1, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, ws.WORK, 1, 0, ws.RWORK, 1, 0 );

				// Stride 2 (matrices: both strides doubled), offset 3, NaN elsewhere:
				APv = new Float64Array( tc.ap );
				AP2 = new Complex128Array( 3 + ( 2 * APv.length / 2 ) );
				APv2 = new Float64Array( AP2.buffer );
				APv2.fill( NaN );
				for ( i = 0; i < APv.length / 2; i++ ) {
					APv2[ 2 * ( 3 + ( 2 * i ) ) ] = APv[ 2 * i ];
					APv2[ ( 2 * ( 3 + ( 2 * i ) ) ) + 1 ] = APv[ ( 2 * i ) + 1 ];
				}
				B2 = new Complex128Array( 3 + ( 2 * N * nrhs ) );
				X2 = new Complex128Array( 3 + ( 2 * N * nrhs ) );
				Bv2 = new Float64Array( B2.buffer );
				Xv2 = new Float64Array( X2.buffer );
				Bv2.fill( NaN );
				Xv2.fill( NaN );
				for ( i = 0; i < N * nrhs; i++ ) {
					Bv2[ 2 * ( 3 + ( 2 * i ) ) ] = tc.b[ 2 * i ];
					Bv2[ ( 2 * ( 3 + ( 2 * i ) ) ) + 1 ] = tc.b[ ( 2 * i ) + 1 ];
					Xv2[ 2 * ( 3 + ( 2 * i ) ) ] = tc.x[ 2 * i ];
					Xv2[ ( 2 * ( 3 + ( 2 * i ) ) ) + 1 ] = tc.x[ ( 2 * i ) + 1 ];
				}
				FERR2 = new Float64Array( 3 + ( 2 * nrhs ) ).fill( NaN );
				BERR2 = new Float64Array( 3 + ( 2 * nrhs ) ).fill( NaN );
				ws2 = createWorkspace( N );
				ztprfs( tc.name.split( '_' )[ 1 ], transes[ a ], diags[ d ], N, nrhs, AP2, 2, 3, B2, 2, 2 * N, 3, X2, 2, 2 * N, 3, FERR2, 2, 3, BERR2, 2, 3, ws2.WORK, 1, 0, ws2.RWORK, 1, 0 );
				for ( j = 0; j < nrhs; j++ ) {
					assert.ok( Object.is( FERR2[ 3 + ( 2 * j ) ], FERR[ j ] ), tc.name + ' ' + transes[ a ] + ' ' + diags[ d ] + ' ferr ' + FERR2[ 3 + ( 2 * j ) ] + ' vs ' + FERR[ j ] );
					assert.ok( Object.is( BERR2[ 3 + ( 2 * j ) ], BERR[ j ] ), tc.name + ' ' + transes[ a ] + ' ' + diags[ d ] + ' berr ' + BERR2[ 3 + ( 2 * j ) ] + ' vs ' + BERR[ j ] );
				}
			}
		}
	}
});
