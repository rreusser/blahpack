/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgesvx from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import fact_n_trans_n from './fixtures/fact_n_trans_n.json' with { type: 'json' };
import fact_n_trans_c from './fixtures/fact_n_trans_c.json' with { type: 'json' };
import fact_e from './fixtures/fact_e.json' with { type: 'json' };
import fact_f from './fixtures/fact_f.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import fact_e_trans_c from './fixtures/fact_e_trans_c.json' with { type: 'json' };
import fact_f_equed_b_trans_n from './fixtures/fact_f_equed_b_trans_n.json' with { type: 'json' };
import fact_f_equed_b_trans_c from './fixtures/fact_f_equed_b_trans_c.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };
import bad_scale_row_zero from './fixtures/bad_scale_row_zero.json' with { type: 'json' };
import bad_scale_row_negative from './fixtures/bad_scale_row_negative.json' with { type: 'json' };
import bad_scale_col_zero from './fixtures/bad_scale_col_zero.json' with { type: 'json' };
import bad_scale_col_negative from './fixtures/bad_scale_col_negative.json' with { type: 'json' };
import bad_scale_both from './fixtures/bad_scale_both.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_equil from './fixtures/nrhs_zero_equil.json' with { type: 'json' };
import n_zero_nrhs2 from './fixtures/n_zero_nrhs2.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are equal element by element, bit for bit (signed zeros included).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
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
* Complex matrix-vector multiply: b = A*x (col-major, interleaved re/im).
*/
function zmatvec( Adata, xdata, N ) {
	let are, aim, xre, xim;
	const b = new Float64Array( 2 * N );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			are = Adata[ 2 * ( i + j * N ) ];
			aim = Adata[ 2 * ( i + j * N ) + 1 ];
			xre = xdata[ 2 * j ];
			xim = xdata[ 2 * j + 1 ];
			b[ 2 * i ] += are * xre - aim * xim;
			b[ 2 * i + 1 ] += are * xim + aim * xre;
		}
	}
	return b;
}

/**
* Complex matrix-conjugate-transpose-vector multiply: b = A^H * x.
*/
function zmatvecH( Adata, xdata, N ) {
	let are, aim, xre, xim;
	const b = new Float64Array( 2 * N );
	let i, j;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			are = Adata[ 2 * ( j + i * N ) ];
			aim = -Adata[ 2 * ( j + i * N ) + 1 ];
			xre = xdata[ 2 * j ];
			xim = xdata[ 2 * j + 1 ];
			b[ 2 * i ] += are * xre - aim * xim;
			b[ 2 * i + 1 ] += are * xim + aim * xre;
		}
	}
	return b;
}

// Map Fortran equed chars to long-form strings
const EQUED_MAP = {
	'N': 'none',
	'R': 'row',
	'C': 'column',
	'B': 'both'
};

// 3x3 test matrix data (interleaved re/im, col-major)
const A_DATA = [
	4,
	1,
	1,
	-1,
	0.5,
	0.2,
	1,
	0.5,
	3,
	2,
	1,
	-0.5,
	0.5,
	0.1,
	1,
	0.3,
	2,
	1
];

/**
* Create workspace arrays for zgesvx.
*/
function makeWork( n ) {
	return {
		'WORK': new Complex128Array( 2 * Math.max( 1, n ) ),
		'RWORK': new Float64Array( 2 * Math.max( 1, n ) )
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

// TESTS //

test( 'zgesvx: fact_N_trans_N', function t() {
	const rcond = new Float64Array( 1 );

	const tc = fact_n_trans_n;
	const n = 3;
	const nrhs = 1;
	const A = new Complex128Array( A_DATA.slice() );
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const bData = zmatvec( A_DATA, [ 1, 0, 1, 0, 1, 0 ], n );
	const B = new Complex128Array( bData );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgesvx( 'not-factored', 'no-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.strictEqual( w.RWORK[ 0 ], tc.rpvgrw, 'rpvgrw' );
});

test( 'zgesvx: fact_N_trans_C', function t() {
	const rcond = new Float64Array( 1 );

	const tc = fact_n_trans_c;
	const n = 3;
	const nrhs = 1;
	const A = new Complex128Array( A_DATA.slice() );
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const bData = zmatvecH( A_DATA, [ 1, 0, 1, 0, 1, 0 ], n );
	const B = new Complex128Array( bData );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgesvx( 'not-factored', 'conjugate-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgesvx: fact_E (equilibrate)', function t() {
	const rcond = new Float64Array( 1 );

	const tc = fact_e;
	const n = 3;
	const nrhs = 1;
	const A = new Complex128Array([
		1e6,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		1e-3,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		1e3,
		0
	]);
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const B = new Complex128Array( [ 1e6 + 2, 0, 2.001, 0, 1.002e3, 0 ] );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgesvx( 'equilibrate', 'no-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgesvx: fact_F (pre-factored)', function t() {
	const rcond = new Float64Array( 1 );
	const rcondOut = new Float64Array( 1 );
	let bData, A, B, X;

	const tc = fact_f;
	const n = 3;
	const nrhs = 1;
	A = new Complex128Array( A_DATA.slice() );
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	bData = zmatvec( A_DATA, [ 1, 0, 1, 0, 1, 0 ], n );
	B = new Complex128Array( bData );
	X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	zgesvx( 'not-factored', 'no-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	A = new Complex128Array( A_DATA.slice() );
	bData = zmatvec( A_DATA, [ 2, 1, -1, 1, 0.5, -0.5 ], n );
	B = new Complex128Array( bData );
	X = new Complex128Array( n * nrhs );
	const equed2 = [ 'none' ];
	const info = zgesvx( 'factored', 'no-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed2, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcondOut, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed2[ 0 ], EQUED_MAP[ tc.equed ] );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( rcondOut[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgesvx: singular', function t() {
	const rcond = new Float64Array( 1 );

	const tc = singular;
	const n = 3;
	const nrhs = 1;
	const A = new Complex128Array([
		1,
		0,
		2,
		0,
		3,
		0,
		1,
		0,
		2,
		0,
		3,
		0,
		1,
		0,
		2,
		0,
		3,
		0
	]);
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const B = new Complex128Array( [ 1, 0, 2, 0, 3, 0 ] );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgesvx( 'not-factored', 'no-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.ok( info > 0, 'info > 0 for singular matrix' );
	assert.equal( rcond[ 0 ], tc.rcond );
});

test( 'zgesvx: n_zero', function t() {
	const rcond = new Float64Array( 1 );

	const A = new Complex128Array( 1 );
	const AF = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const r = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 2 );
	const equed = [ 'none' ];
	const info = zgesvx( 'not-factored', 'no-transpose', 0, 1, A, 1, 1, 0, AF, 1, 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 1, 0, X, 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( rcond[ 0 ], 1.0 );
	assert.equal( RWORK[ 0 ], 1.0 );
});

test( 'zgesvx: multi_rhs', function t() {
	const rcond = new Float64Array( 1 );
	let i;

	const tc = multi_rhs;
	const n = 3;
	const nrhs = 2;
	const A = new Complex128Array( A_DATA.slice() );
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const b1 = zmatvec( A_DATA, [ 1, 0, 1, 0, 1, 0 ], n );
	const b2 = zmatvec( A_DATA, [ 2, 1, -1, 1, 0.5, -0.5 ], n );
	const Bdata = new Float64Array( 2 * n * nrhs );
	for ( i = 0; i < 2 * n; i++ ) {
		Bdata[ i ] = b1[ i ];
		Bdata[ 2 * n + i ] = b2[ i ];
	}
	const B = new Complex128Array( Bdata );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgesvx( 'not-factored', 'no-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgesvx: fact_E_trans_C', function t() {
	const rcond = new Float64Array( 1 );

	const tc = fact_e_trans_c;
	const n = 3;
	const nrhs = 1;
	const A = new Complex128Array([
		1e6,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		1e-3,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		1e3,
		0
	]);
	const AF = new Complex128Array( n * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const B = new Complex128Array( [ 1e6 + 2, 0, 2.001, 0, 1.002e3, 0 ] );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgesvx( 'equilibrate', 'conjugate-transpose', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgesvx: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// A is -I, already equilibrated and factored, so the solve leaves signed zeros in X (refinement makes no correction); gfortran scales by the complex ( s, +0 ).
	const Z = [ 1, -0, -0, -1, -0, 1, -1, 0, 2, -3, -0, -2 ];
	const r = new Float64Array( [ 0.5, 4.0, 2.0 ] );
	const c = new Float64Array( [ 2.0, 0.25, 3.0 ] );
	const IPIV = new Int32Array( [ 0, 1, 2 ] );
	const WORK = new Complex128Array( 20 );
	const RWORK = new Float64Array( 20 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const rcond = new Float64Array( 1 );
	let equed;
	let info;
	let B;
	let X;

	B = new Complex128Array( Z );
	X = new Complex128Array( 6 );
	equed = [ 'both' ];
	info = zgesvx( 'factored', 'no-transpose', 3, 2, new Complex128Array( [ -1, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, -1, 0 ] ), 1, 3, 0, new Complex128Array( [ -1, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, -1, 0 ] ), 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, signed_zeros.info_notrans );
	assertReference( reinterpret( B, 0 ), signed_zeros.b_notrans, 'b_notrans' );
	assertReference( reinterpret( X, 0 ), signed_zeros.x_notrans, 'x_notrans' );

	B = new Complex128Array( Z );
	X = new Complex128Array( 6 );
	equed = [ 'both' ];
	info = zgesvx( 'factored', 'conjugate-transpose', 3, 2, new Complex128Array( [ -1, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, -1, 0 ] ), 1, 3, 0, new Complex128Array( [ -1, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, -1, 0 ] ), 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, signed_zeros.info_trans );
	assertReference( reinterpret( B, 0 ), signed_zeros.b_trans, 'b_trans' );
	assertReference( reinterpret( X, 0 ), signed_zeros.x_trans, 'x_trans' );
});

test( 'zgesvx: FACT=F, EQUED=B, ROWCND and COLCND from the supplied R and C (TRANS=N and C)', function t() {
	const cases = [ [ 'no-transpose', fact_f_equed_b_trans_n ], [ 'conjugate-transpose', fact_f_equed_b_trans_c ] ];
	const n = 3;
	let rcond;
	let equed;
	let IPIV;
	let FERR;
	let BERR;
	let info;
	let AF;
	let Xv;
	let tc;
	let r;
	let c;
	let w;
	let X;
	let k;
	let i;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ][ 1 ];
		AF = new Complex128Array( n * n );
		IPIV = new Int32Array( n );
		r = new Float64Array( n );
		c = new Float64Array( n );
		X = new Complex128Array( n );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		rcond = new Float64Array( 1 );
		w = makeWork( n );
		equed = [ 'none' ];
		zgesvx( 'not-factored', 'no-transpose', n, 1, new Complex128Array( A_DATA.slice() ), 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] ), 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len

		// Smallest and largest scale factors are not the first ones:
		r = new Float64Array( [ 0.5, 4.0, 2.0 ] );
		c = new Float64Array( [ 3.0, 0.25, 1.0 ] );
		equed = [ 'both' ];
		info = zgesvx( 'factored', cases[ k ][ 0 ], n, 1, new Complex128Array( A_DATA.slice() ), 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, new Complex128Array( [ 1, 2, -1, 0.5, 0.25, -3 ] ), 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info );
		assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
		Xv = reinterpret( X, 0 );
		for ( i = 0; i < 2 * n; i++ ) {
			assert.ok( Math.abs( Xv[ i ] - tc.x[ i ] ) <= 1e-12 * Math.abs( tc.x[ i ] ), 'x[' + i + ']' );
		}
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-12 * tc.ferr[ 0 ], 'ferr: expected ' + tc.ferr[ 0 ] + ', got ' + FERR[ 0 ] );
		assert.ok( Math.abs( BERR[ 0 ] - tc.berr[ 0 ] ) <= 1e-12 * tc.berr[ 0 ], 'berr: expected ' + tc.berr[ 0 ] + ', got ' + BERR[ 0 ] );
		assert.ok( Math.abs( rcond[ 0 ] - tc.rcond ) <= 1e-12 * tc.rcond, 'rcond' );
		assert.strictEqual( w.RWORK[ 0 ], tc.rpvgrw, 'rpvgrw' );
	}
});

test( 'zgesvx: FACT=F with a scale factor that is not positive returns INFO = -11 (R) or -12 (C) and touches nothing', function t() {
	const cases = [ bad_scale_row_zero, bad_scale_row_negative, bad_scale_col_zero, bad_scale_col_negative, bad_scale_both ];
	const n = 3;
	let rcond;
	let equed;
	let IPIV;
	let FERR;
	let BERR;
	let info;
	let AF;
	let tc;
	let r;
	let c;
	let w;
	let B;
	let X;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		AF = new Complex128Array( n * n );
		IPIV = new Int32Array( n );
		X = new Complex128Array( n );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		rcond = new Float64Array( 1 );
		w = makeWork( n );
		equed = [ 'none' ];
		zgesvx( 'not-factored', 'no-transpose', n, 1, new Complex128Array( A_DATA.slice() ), 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, new Float64Array( n ), 1, 0, new Float64Array( n ), 1, 0, new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] ), 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len

		r = new Float64Array( tc.r );
		c = new Float64Array( tc.c );
		B = new Complex128Array( [ 1, 2, -1, 0.5, 0.25, -3 ] );
		X = new Complex128Array( [ -7, -7, -7, -7, -7, -7 ] );
		FERR = new Float64Array( [ -7.0 ] );
		BERR = new Float64Array( [ -7.0 ] );
		rcond = new Float64Array( [ -7.0 ] );
		equed = [ EQUED_MAP[ tc.equed ] ];
		info = zgesvx( 'factored', 'no-transpose', n, 1, new Complex128Array( A_DATA.slice() ), 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ': info' );
		assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ], tc.name + ': equed' );
		assertArrayEqual( toArray( reinterpret( X, 0 ) ), tc.x, tc.name + ': x' );
		assertArrayEqual( toArray( reinterpret( B, 0 ) ), tc.b, tc.name + ': b' );
		assertArrayEqual( toArray( FERR ), tc.ferr, tc.name + ': ferr' );
		assertArrayEqual( toArray( BERR ), tc.berr, tc.name + ': berr' );
		assert.strictEqual( rcond[ 0 ], tc.rcond, tc.name + ': rcond' );
		assertArrayEqual( toArray( r ), tc.r, tc.name + ': r' );
		assertArrayEqual( toArray( c ), tc.c, tc.name + ': c' );
	}
});

test( 'zgesvx: NRHS=0 still factors A and computes RCOND and the reciprocal pivot growth factor', function t() {
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const IPIV = new Int32Array( 3 );
	const tc = nrhs_zero;
	const AF = new Complex128Array( 9 );
	const A = new Complex128Array( [ 1, 1, 4, -1, 0.5, 2, 1, 0.5, 3, 2, 5, -0.5, 3, 0.1, 1, 0.3, 2, 1 ] );
	const w = makeWork( 3 );
	let info;
	reinterpret( AF, 0 ).fill( -7.0 );
	w.RWORK[ 0 ] = -7.0;
	info = zgesvx( 'not-factored', 'no-transpose', 3, 0, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 0, new Complex128Array( 3 ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assertArrayEqual( toArray( reinterpret( AF, 0 ) ), tc.af, 'af' );
	assertArrayEqual( toArray( IPIV ), tc.ipiv.map( function sub1( v ) {
		return v - 1;
	}), 'ipiv' );
	assert.strictEqual( w.RWORK[ 0 ], tc.rpvgrw, 'rpvgrw' );
});

test( 'zgesvx: NRHS=0 with FACT=E equilibrates, factors A and computes RCOND', function t() {
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const IPIV = new Int32Array( 3 );
	const tc = nrhs_zero_equil;
	const AF = new Complex128Array( 9 );
	const A = new Complex128Array( [ 1.0e6, 0, 1, 0, 1, 0, 1, 0, 1.0e-3, 0, 1, 0, 1, 0, 1, 0, 1.0e3, 0 ] );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const w = makeWork( 3 );
	let info;
	reinterpret( AF, 0 ).fill( -7.0 );
	w.RWORK[ 0 ] = -7.0;
	info = zgesvx( 'equilibrate', 'no-transpose', 3, 0, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, new Complex128Array( 3 ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], EQUED_MAP[ tc.equed ] );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assertArrayEqual( toArray( reinterpret( A, 0 ) ), tc.a, 'a' );
	assertArrayEqual( toArray( reinterpret( AF, 0 ) ), tc.af, 'af' );
	assertArrayEqual( toArray( r ), tc.r, 'r' );
	assertArrayEqual( toArray( c ), tc.c, 'c' );
	assertArrayEqual( toArray( IPIV ), tc.ipiv.map( function sub1( v ) {
		return v - 1;
	}), 'ipiv' );
	assert.strictEqual( w.RWORK[ 0 ], tc.rpvgrw, 'rpvgrw' );
});

test( 'zgesvx: N=0 sets RCOND = 1, FERR = BERR = 0 for every right-hand side, and RWORK[0] = 1', function t() {
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const FERR = new Float64Array( [ -7.0, -7.0 ] );
	const BERR = new Float64Array( [ -7.0, -7.0 ] );
	const tc = n_zero_nrhs2;
	const w = makeWork( 0 );
	let info;
	w.RWORK[ 0 ] = -7.0;
	info = zgesvx( 'not-factored', 'no-transpose', 0, 2, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, equed, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
	assert.strictEqual( w.RWORK[ 0 ], tc.rpvgrw, 'rpvgrw' );
});
