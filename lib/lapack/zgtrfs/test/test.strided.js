/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgttrf from './../../zgttrf/lib/base.js';
import zgttrs from './../../zgttrs/lib/base.js';
import zgtrfs from './../lib/strided.js';

// FIXTURES //

import basic_notrans from './fixtures/basic_notrans.json' with { type: 'json' };
import basic_conjtrans from './fixtures/basic_conjtrans.json' with { type: 'json' };
import multi_rhs_notrans from './fixtures/multi_rhs_notrans.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import pivot_5x5_notrans from './fixtures/pivot_5x5_notrans.json' with { type: 'json' };
import safe1_notrans from './fixtures/safe1_notrans.json' with { type: 'json' };
import safe1_conjtrans from './fixtures/safe1_conjtrans.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are equal element by element, bit for bit (signed zeros included).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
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

test( 'zgtrfs: basic_notrans', function t() {

	const tc = basic_notrans;
	const n = 4;
	const nrhs = 1;
	const DL = new Complex128Array( [ 2, 1, 1, -1, 3, 0.5 ] );
	const d = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DU = new Complex128Array( [ 1, 0.5, -1, 1, 2, 1 ] );
	const B = new Complex128Array( [ 5, 1.5, 6, 4, 6, 1, 9, -0.5 ] );
	const DLF = new Complex128Array( [ 2, 1, 1, -1, 3, 0.5 ] );
	const DF = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DUF = new Complex128Array( [ 1, 0.5, -1, 1, 2, 1 ] );
	const DU2 = new Complex128Array( n );
	const IPIV = new Int32Array( n );
	zgttrf( n, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const X = new Complex128Array( [ 5, 1.5, 6, 4, 6, 1, 9, -0.5 ] );
	zgttrs( 'no-transpose', n, nrhs, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, X, 1, n, 0 ); // eslint-disable-line max-len
	const WORK = new Complex128Array( 2 * n );
	const RWORK = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const info = zgtrfs( 'no-transpose', n, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, n, 0, X, 1, n, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zgtrfs: basic_conjtrans', function t() {

	const tc = basic_conjtrans;
	const n = 4;
	const nrhs = 1;
	const DL = new Complex128Array( [ 2, 1, 1, -1, 3, 0.5 ] );
	const d = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DU = new Complex128Array( [ 1, 0.5, -1, 1, 2, 1 ] );
	const B = new Complex128Array( [ 6, -2, 7, -1.5, 5, -2.5, 8, 0 ] );
	const DLF = new Complex128Array( [ 2, 1, 1, -1, 3, 0.5 ] );
	const DF = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DUF = new Complex128Array( [ 1, 0.5, -1, 1, 2, 1 ] );
	const DU2 = new Complex128Array( n );
	const IPIV = new Int32Array( n );
	zgttrf( n, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const X = new Complex128Array( [ 6, -2, 7, -1.5, 5, -2.5, 8, 0 ] );
	zgttrs( 'conjugate-transpose', n, nrhs, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, X, 1, n, 0 ); // eslint-disable-line max-len
	const WORK = new Complex128Array( 2 * n );
	const RWORK = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const info = zgtrfs( 'conjugate-transpose', n, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, n, 0, X, 1, n, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zgtrfs: multi_rhs_notrans', function t() {

	const tc = multi_rhs_notrans;
	const n = 4;
	const nrhs = 2;
	const DL = new Complex128Array( [ 2, 1, 1, -1, 3, 0.5 ] );
	const d = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DU = new Complex128Array( [ 1, 0.5, -1, 1, 2, 1 ] );
	const Bdata = new Float64Array( 2 * n * nrhs );
	Bdata[ 0 ] = 5;
	Bdata[ 1 ] = 1.5;
	Bdata[ 2 ] = 6;
	Bdata[ 3 ] = 4;
	Bdata[ 4 ] = 6;
	Bdata[ 5 ] = 1;
	Bdata[ 6 ] = 9;
	Bdata[ 7 ] = -0.5;
	Bdata[ 8 ] = 5.5;
	Bdata[ 9 ] = 5;
	Bdata[ 10 ] = 12;
	Bdata[ 11 ] = 2;
	Bdata[ 12 ] = 4;
	Bdata[ 13 ] = 0;
	Bdata[ 14 ] = 7.25;
	Bdata[ 15 ] = 0.75;
	const B = new Complex128Array( Bdata );
	const DLF = new Complex128Array( [ 2, 1, 1, -1, 3, 0.5 ] );
	const DF = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DUF = new Complex128Array( [ 1, 0.5, -1, 1, 2, 1 ] );
	const DU2 = new Complex128Array( n );
	const IPIV = new Int32Array( n );
	zgttrf( n, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const Xdata = new Float64Array( Bdata.slice() );
	const X = new Complex128Array( Xdata );
	zgttrs( 'no-transpose', n, nrhs, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, X, 1, n, 0 ); // eslint-disable-line max-len
	const WORK = new Complex128Array( 2 * n );
	const RWORK = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const info = zgtrfs( 'no-transpose', n, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, n, 0, X, 1, n, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ).slice( 0, 2 * n ), tc.x1, 'x1' );
	assertArrayEqual( toArray( Xv ).slice( 2 * n, 4 * n ), tc.x2, 'x2' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zgtrfs: n_one', function t() {

	const tc = n_one;
	const nrhs = 1;
	const d = new Complex128Array( [ 3, 2 ] );
	const DL = new Complex128Array( 1 );
	const DU = new Complex128Array( 1 );
	const B = new Complex128Array( [ 3, 2 ] );
	const DF = new Complex128Array( [ 3, 2 ] );
	const DLF = new Complex128Array( 1 );
	const DUF = new Complex128Array( 1 );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	zgttrf( 1, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const X = new Complex128Array( [ 3, 2 ] );
	zgttrs( 'no-transpose', 1, nrhs, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, X, 1, 1, 0 ); // eslint-disable-line max-len
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const info = zgtrfs( 'no-transpose', 1, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zgtrfs: n_zero', function t() {

	const tc = n_zero;
	const DL = new Complex128Array( 1 );
	const d = new Complex128Array( 1 );
	const DU = new Complex128Array( 1 );
	const DLF = new Complex128Array( 1 );
	const DF = new Complex128Array( 1 );
	const DUF = new Complex128Array( 1 );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const info = zgtrfs( 'no-transpose', 0, 1, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'zgtrfs: pivot_5x5_notrans', function t() {

	const tc = pivot_5x5_notrans;
	const n = 5;
	const nrhs = 1;
	const DL = new Complex128Array( [ 5, 1, 7, -2, 1, 3, 2, 0.5 ] );
	const d = new Complex128Array( [ 1, 0.5, 3, 1, 2, -1, 1, 2, 8, 0 ] );
	const DU = new Complex128Array( [ 2, -1, 4, 0, 6, 1, 3, -0.5 ] );
	const B = new Complex128Array( [ 3, -0.5, 12, 2, 15, -2, 5, 4.5, 10, 0.5 ] );
	const DLF = new Complex128Array( [ 5, 1, 7, -2, 1, 3, 2, 0.5 ] );
	const DF = new Complex128Array( [ 1, 0.5, 3, 1, 2, -1, 1, 2, 8, 0 ] );
	const DUF = new Complex128Array( [ 2, -1, 4, 0, 6, 1, 3, -0.5 ] );
	const DU2 = new Complex128Array( n );
	const IPIV = new Int32Array( n );
	zgttrf( n, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const X = new Complex128Array( [ 3, -0.5, 12, 2, 15, -2, 5, 4.5, 10, 0.5 ] );
	zgttrs( 'no-transpose', n, nrhs, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, X, 1, n, 0 ); // eslint-disable-line max-len
	const WORK = new Complex128Array( 2 * n );
	const RWORK = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const info = zgtrfs( 'no-transpose', n, nrhs, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, n, 0, X, 1, n, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	const Xv = reinterpret( X, 0 );
	assertArrayEqual( toArray( Xv ), tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zgtrfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i CABS1(X(i)) with LSTRES reset to zero first; since max(CABS1(X)) = 0.75*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.25, 0.125, -0.125, 0.25, 0.5, -0.25 ];
	const bs = [ 0.875, 0.75, 0.25, 0.875, 1.875, -0.75 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const DL = new Complex128Array( [ 1, 0, 1, 0 ] );
	const D = new Complex128Array( [ 4, 0, 4, 0, 4, 0 ] );
	const DU = new Complex128Array( [ 1, 0, 1, 0 ] );
	const DLF = new Complex128Array( reinterpret( DL, 0 ) );
	const DF = new Complex128Array( reinterpret( D, 0 ) );
	const DUF = new Complex128Array( reinterpret( DU, 0 ) );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( 3 );
	zgttrf( 3, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	for ( k = 0; k < 2; k++ ) {
		scale = ( k === 0 ) ? 1.0 : 8.0;
		const X = new Complex128Array( 3 );
		const B = new Complex128Array( 3 );
		const xv = reinterpret( X, 0 );
		const bv = reinterpret( B, 0 );
		for ( i = 0; i < 6; i++ ) {
			xv[ i ] = scale * xs[ i ];
			bv[ i ] = scale * bs[ i ];
		}
		const FERR = new Float64Array( 1 );
		const BERR = new Float64Array( 1 );
		const WORK = new Complex128Array( 6 );
		const RWORK = new Float64Array( 3 );
		info = zgtrfs( 'no-transpose', 3, 1, DL, 1, 0, D, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'zgtrfs: row and column 3 decoupled with B(3) = 0 takes the SAFE1 branch of BERR', function t() {
	const cases = [ [ 'no-transpose', safe1_notrans ], [ 'conjugate-transpose', safe1_conjtrans ] ];
	let RWORK;
	let trans;
	let WORK;
	let FERR;
	let BERR;
	let IPIV;
	let info;
	let DLF;
	let DUF;
	let DU2;
	let DF;
	let tc;
	let X;
	let i;
	const n = 4;
	const DL = new Complex128Array( [ 2, 1, 0, 0, 0, 0 ] );
	const d = new Complex128Array( [ 4, 1, 5, 2, 3, 1, 6, -1 ] );
	const DU = new Complex128Array( [ 1, 0.5, 0, 0, 0, 0 ] );
	const B = new Complex128Array( [ 5, 1.5, 6, 4, 0, 0, 9, -0.5 ] );
	for ( i = 0; i < cases.length; i++ ) {
		trans = cases[ i ][ 0 ];
		tc = cases[ i ][ 1 ];
		DLF = new Complex128Array( reinterpret( DL, 0 ) );
		DF = new Complex128Array( reinterpret( d, 0 ) );
		DUF = new Complex128Array( reinterpret( DU, 0 ) );
		DU2 = new Complex128Array( n );
		IPIV = new Int32Array( n );
		zgttrf( n, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
		X = new Complex128Array( reinterpret( B, 0 ) );
		zgttrs( trans, n, 1, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, X, 1, n, 0 ); // eslint-disable-line max-len
		WORK = new Complex128Array( 2 * n );
		RWORK = new Float64Array( n );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = zgtrfs( trans, n, 1, DL, 1, 0, d, 1, 0, DU, 1, 0, DLF, 1, 0, DF, 1, 0, DUF, 1, 0, DU2, 1, 0, IPIV, 1, 0, B, 1, n, 0, X, 1, n, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ' info' );
		assertArrayEqual( toArray( reinterpret( X, 0 ) ), tc.x, tc.name + ' x' );
		assertArrayEqual( toArray( BERR ), tc.berr, tc.name + ' berr' );
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-12 * tc.ferr[ 0 ], tc.name + ' ferr ' + FERR[ 0 ] + ' vs ' + tc.ferr[ 0 ] ); // eslint-disable-line max-len
	}
});
