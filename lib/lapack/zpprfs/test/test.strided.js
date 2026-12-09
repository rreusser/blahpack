/* eslint-disable no-restricted-syntax, max-lines-per-function */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zpptrf from './../../zpptrf/lib/base.js';
import zpptrs from './../../zpptrs/lib/base.js';
import { reinterpret } from '../../../util.js';
import zpprfs from './../lib/strided.js';

// FIXTURES //

import basic_upper_3x3 from './fixtures/basic_upper_3x3.json' with { type: 'json' };
import basic_lower_3x3 from './fixtures/basic_lower_3x3.json' with { type: 'json' };
import multi_rhs_3x3 from './fixtures/multi_rhs_3x3.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import perturbed_upper from './fixtures/perturbed_upper.json' with { type: 'json' };
import perturbed_lower from './fixtures/perturbed_lower.json' with { type: 'json' };
import safe1_upper from './fixtures/safe1_upper.json' with { type: 'json' };
import safe1_lower from './fixtures/safe1_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Converts a Float64Array to an array.
*
* @private
* @param {Float64Array} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	let i;

	const out = [];
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Creates a Complex128Array from interleaved real/imaginary doubles.
*
* @private
* @param {Array} arr - interleaved real/imaginary values
* @returns {Complex128Array} complex array
*/
function c128( arr ) {
	return new Complex128Array( new Float64Array( arr ) );
}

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


// TESTS //

test( 'zpprfs is a function', function t() {
	assert.equal( typeof zpprfs, 'function' );
});

test( 'zpprfs: basic_upper_3x3', function t() {

	const tc = basic_upper_3x3;
	const ap = c128( tc.AP );
	const afp = c128( tc.AFP );
	const b = c128( tc.B );
	const x = c128( tc.B );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	// Refine from the zpptrs solution, as the Fortran test does.
	zpptrs( 'upper', 3, 1, afp, 1, 0, x, 1, 3, 0 );
	const info = zpprfs( 'upper', 3, 1, ap, 1, 0, afp, 1, 0, b, 1, 3, 0, x, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const xv = toArray( new Float64Array( x.buffer, x.byteOffset, 6 ) );
	assertArrayEqual( xv, tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zpprfs: basic_lower_3x3', function t() {

	const tc = basic_lower_3x3;
	const ap = c128( tc.AP );
	const afp = c128( tc.AFP );
	const b = c128( tc.B );
	const x = c128( tc.B );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	// Refine from the zpptrs solution, as the Fortran test does.
	zpptrs( 'lower', 3, 1, afp, 1, 0, x, 1, 3, 0 );
	const info = zpprfs( 'lower', 3, 1, ap, 1, 0, afp, 1, 0, b, 1, 3, 0, x, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const xv = toArray( new Float64Array( x.buffer, x.byteOffset, 6 ) );
	assertArrayEqual( xv, tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zpprfs: multi_rhs_3x3', function t() {

	const tc = multi_rhs_3x3;
	const ap = c128( tc.AP );
	const afp = c128( tc.AFP );
	const b = c128( tc.B );
	const x = c128( tc.B );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	// Refine from the zpptrs solution, as the Fortran test does.
	zpptrs( 'upper', 3, 2, afp, 1, 0, x, 1, 3, 0 );
	const info = zpprfs( 'upper', 3, 2, ap, 1, 0, afp, 1, 0, b, 1, 3, 0, x, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const xv = toArray( new Float64Array( x.buffer, x.byteOffset, 12 ) );
	assertArrayEqual( xv, tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zpprfs: n_zero', function t() {

	const ap = c128( [ 1.0, 0.0 ] );
	const afp = c128( [ 1.0, 0.0 ] );
	const b = c128( [ 1.0, 0.0 ] );
	const x = c128( [ 1.0, 0.0 ] );
	const FERR = new Float64Array( [ -1.0 ] );
	const BERR = new Float64Array( [ -1.0 ] );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	const info = zpprfs( 'upper', 0, 1, ap, 1, 0, afp, 1, 0, b, 1, 1, 0, x, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( FERR[ 0 ], 0.0 );
	assert.equal( BERR[ 0 ], 0.0 );
});

test( 'zpprfs: nrhs_zero', function t() {

	const ap = c128( [ 1.0, 0.0 ] );
	const afp = c128( [ 1.0, 0.0 ] );
	const b = c128( [ 1.0, 0.0 ] );
	const x = c128( [ 1.0, 0.0 ] );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 3 );
	const info = zpprfs( 'upper', 3, 0, ap, 1, 0, afp, 1, 0, b, 1, 3, 0, x, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
});

test( 'zpprfs: n_one', function t() {

	const tc = n_one;
	const ap = c128( tc.AP );
	const afp = c128( tc.AFP );
	const b = c128( tc.B );
	const x = c128( tc.B );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	// Refine from the zpptrs solution, as the Fortran test does.
	zpptrs( 'upper', 1, 1, afp, 1, 0, x, 1, 1, 0 );
	const info = zpprfs( 'upper', 1, 1, ap, 1, 0, afp, 1, 0, b, 1, 1, 0, x, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const xv = toArray( new Float64Array( x.buffer, x.byteOffset, 2 ) );
	assertArrayEqual( xv, tc.x, 'x' );
	assertArrayEqual( toArray( FERR ), tc.ferr, 'ferr' );
	assertArrayEqual( toArray( BERR ), tc.berr, 'berr' );
});

test( 'zpprfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i CABS1(X(i)) with LSTRES reset to zero first; since max(CABS1(X)) = 0.75*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.25, 0.125, -0.125, 0.25, 0.5, -0.25 ];
	const bs = [ 0.875, 0.75, 0.25, 0.875, 1.875, -0.75 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const AP = new Complex128Array( [ 4, 0, 1, 0, 4, 0, 0, 0, 1, 0, 4, 0 ] );
	const AFP = new Complex128Array( reinterpret( AP, 0 ) );
	zpptrf( 'upper', 3, AFP, 1, 0 );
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
		info = zpprfs( 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'zpprfs: perturbed X, N=5, and the SAFE1 branch (X, BERR and FERR match the reference)', function t() {
	const cases = [ perturbed_upper, perturbed_lower, safe1_upper, safe1_lower ];
	let FERR;
	let BERR;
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
		X = new Complex128Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = zpprfs( uplo, 5, 1, new Complex128Array( tc.ap ), 1, 0, new Complex128Array( tc.afp ), 1, 0, new Complex128Array( tc.b ), 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 10 ), 1, 0, new Float64Array( 5 ), 1, 0 );
		assert.equal( info, tc.info, tc.name );
		xv = reinterpret( X, 0 );
		for ( k = 0; k < tc.x.length; k++ ) {
			assert.ok( Math.abs( xv[ k ] - tc.x[ k ] ) <= 1e-14 * Math.abs( tc.x[ k ] ), tc.name + ' x[' + k + ']' );
		}
		assert.ok( Math.abs( BERR[ 0 ] - tc.berr[ 0 ] ) <= 1e-13 * tc.berr[ 0 ], tc.name + ' berr ' + BERR[ 0 ] + ' vs ' + tc.berr[ 0 ] );
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-13 * tc.ferr[ 0 ], tc.name + ' ferr ' + FERR[ 0 ] + ' vs ' + tc.ferr[ 0 ] );
	}
});
