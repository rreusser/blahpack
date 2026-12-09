/* eslint-disable no-restricted-syntax, max-statements-per-line, require-jsdoc, max-len, max-statements */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpptrf from '../../dpptrf/lib/base.js';
import dpptrs from '../../dpptrs/lib/base.js';
import dpprfs from './../lib/strided.js';

// FIXTURES //

import basic_upper_3x3 from './fixtures/basic_upper_3x3.json' with { type: 'json' };
import basic_lower_3x3 from './fixtures/basic_lower_3x3.json' with { type: 'json' };
import multi_rhs_3x3 from './fixtures/multi_rhs_3x3.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import illcond_5x5 from './fixtures/illcond_5x5.json' with { type: 'json' };
import perturbed_upper from './fixtures/perturbed_upper.json' with { type: 'json' };
import perturbed_lower from './fixtures/perturbed_lower.json' with { type: 'json' };
import safe1_upper from './fixtures/safe1_upper.json' with { type: 'json' };
import safe1_lower from './fixtures/safe1_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Copies elements from one array to another.
*
* @private
* @param {Float64Array} src - source array
* @param {Float64Array} dst - destination array
*/
function copyArray( src, dst ) {
	let i;
	for ( i = 0; i < src.length; i++ ) {
		dst[ i ] = src[ i ];
	}
}


// TESTS //

test( 'dpprfs is a function', function t() {
	assert.equal( typeof dpprfs, 'function' );
});

test( 'dpprfs: basic_upper_3x3', function t() {
	let info;

	const tc = basic_upper_3x3;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	copyArray( AP, AFP );
	info = dpptrf( 'upper', 3, AFP, 1, 0 );
	assert.equal( info, 0, 'dpptrf' );
	const B = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const X = new Float64Array( 3 );
	copyArray( B, X );
	info = dpptrs( 'upper', 3, 1, AFP, 1, 0, X, 1, 3, 0 );
	assert.equal( info, 0, 'dpptrs' );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	info = dpprfs( 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( X ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});

test( 'dpprfs: basic_lower_3x3', function t() {
	let info;

	const tc = basic_lower_3x3;
	const AP = new Float64Array( [ 4.0, 2.0, 1.0, 5.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	copyArray( AP, AFP );
	info = dpptrf( 'lower', 3, AFP, 1, 0 );
	assert.equal( info, 0, 'dpptrf' );
	const B = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const X = new Float64Array( 3 );
	copyArray( B, X );
	info = dpptrs( 'lower', 3, 1, AFP, 1, 0, X, 1, 3, 0 );
	assert.equal( info, 0, 'dpptrs' );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	info = dpprfs( 'lower', 3, 1, AP, 1, 0, AFP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( X ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});

test( 'dpprfs: multi_rhs_3x3', function t() {
	let info;

	const tc = multi_rhs_3x3;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	copyArray( AP, AFP );
	info = dpptrf( 'upper', 3, AFP, 1, 0 );
	assert.equal( info, 0, 'dpptrf' );
	const B = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
	const X = new Float64Array( 6 );
	copyArray( B, X );
	info = dpptrs( 'upper', 3, 2, AFP, 1, 0, X, 1, 3, 0 );
	assert.equal( info, 0, 'dpptrs' );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	info = dpprfs( 'upper', 3, 2, AP, 1, 0, AFP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	const xOut = new Float64Array( X.buffer );
	assert.deepStrictEqual( Array.from( xOut ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});

test( 'dpprfs: n_zero', function t() {

	const tc = n_zero;
	const AP = new Float64Array( 1 );
	const AFP = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const X = new Float64Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 3 );
	const IWORK = new Int32Array( 1 );
	const info = dpprfs( 'upper', 0, 1, AP, 1, 0, AFP, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.strictEqual( FERR[ 0 ], tc.ferr[ 0 ], 'ferr' );
	assert.strictEqual( BERR[ 0 ], tc.berr[ 0 ], 'berr' );
});

test( 'dpprfs: nrhs_zero', function t() {

	const tc = nrhs_zero;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( 6 );
	copyArray( AP, AFP );
	const B = new Float64Array( 3 );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 9 );
	const IWORK = new Int32Array( 3 );
	const info = dpprfs( 'upper', 3, 0, AP, 1, 0, AFP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
});

test( 'dpprfs: n_one', function t() {
	let info;

	const tc = n_one;
	const AP = new Float64Array( [ 4.0 ] );
	const AFP = new Float64Array( 1 );
	copyArray( AP, AFP );
	info = dpptrf( 'upper', 1, AFP, 1, 0 );
	assert.equal( info, 0, 'dpptrf' );
	const B = new Float64Array( [ 2.0 ] );
	const X = new Float64Array( 1 );
	copyArray( B, X );
	info = dpptrs( 'upper', 1, 1, AFP, 1, 0, X, 1, 1, 0 );
	assert.equal( info, 0, 'dpptrs' );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 3 );
	const IWORK = new Int32Array( 1 );
	info = dpprfs( 'upper', 1, 1, AP, 1, 0, AFP, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( X ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});

test( 'dpprfs: illcond_5x5', function t() {
	let info;

	const tc = illcond_5x5;
	const AP = new Float64Array([
		100.0,
		10.0,
		100.0,
		1.0,
		10.0,
		100.0,
		0.1,
		1.0,
		10.0,
		100.0,
		0.01,
		0.1,
		1.0,
		10.0,
		100.0
	]);
	const AFP = new Float64Array( 15 );
	copyArray( AP, AFP );
	info = dpptrf( 'upper', 5, AFP, 1, 0 );
	assert.equal( info, 0, 'dpptrf' );
	const B = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	const X = new Float64Array( 5 );
	copyArray( B, X );
	info = dpptrs( 'upper', 5, 1, AFP, 1, 0, X, 1, 5, 0 );
	assert.equal( info, 0, 'dpptrs' );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 15 );
	const IWORK = new Int32Array( 5 );
	info = dpprfs( 'upper', 5, 1, AP, 1, 0, AFP, 1, 0, B, 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( X ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});

test( 'dpprfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i |X(i)| with LSTRES reset to zero first; since max(|X|) = 0.5*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.5, -0.25, 0.125 ];
	const bs = [ 1.75, -0.375, 0.25 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const AP = new Float64Array( [ 4, 1, 4, 0, 1, 4 ] );
	const AFP = new Float64Array( AP );
	dpptrf( 'upper', 3, AFP, 1, 0 );
	for ( k = 0; k < 2; k++ ) {
		scale = ( k === 0 ) ? 1.0 : 8.0;
		const X = new Float64Array( 3 );
		const B = new Float64Array( 3 );
		for ( i = 0; i < 3; i++ ) {
			X[ i ] = scale * xs[ i ];
			B[ i ] = scale * bs[ i ];
		}
		const FERR = new Float64Array( 1 );
		const BERR = new Float64Array( 1 );
		const WORK = new Float64Array( 9 );
		const IWORK = new Int32Array( 3 );
		info = dpprfs( 'upper', 3, 1, AP, 1, 0, AFP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'dpprfs: perturbed X, N=5, and the SAFE1 branch (X, BERR and FERR match the reference)', function t() {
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
		X = new Float64Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = dpprfs( uplo, 5, 1, new Float64Array( tc.ap ), 1, 0, new Float64Array( tc.afp ), 1, 0, new Float64Array( tc.b ), 1, 5, 0, X, 1, 5, 0, FERR, 1, 0, BERR, 1, 0, new Float64Array( 15 ), 1, 0, new Int32Array( 5 ), 1, 0 );
		assert.equal( info, tc.info, tc.name );
		xv = X;
		for ( k = 0; k < tc.x.length; k++ ) {
			assert.ok( Math.abs( xv[ k ] - tc.x[ k ] ) <= 1e-14 * Math.abs( tc.x[ k ] ), tc.name + ' x[' + k + ']' );
		}
		assert.ok( Math.abs( BERR[ 0 ] - tc.berr[ 0 ] ) <= 1e-13 * tc.berr[ 0 ], tc.name + ' berr ' + BERR[ 0 ] + ' vs ' + tc.berr[ 0 ] );
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-13 * tc.ferr[ 0 ], tc.name + ' ferr ' + FERR[ 0 ] + ' vs ' + tc.ferr[ 0 ] );
	}
});
