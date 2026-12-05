/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpttrf from './../../zpttrf/lib/base.js';
import zptsvx from './../lib/strided.js';

// FIXTURES //

import fact_n_4x4 from './fixtures/fact_n_4x4.json' with { type: 'json' };
import fact_n_3x3 from './fixtures/fact_n_3x3.json' with { type: 'json' };
import fact_f_4x4 from './fixtures/fact_f_4x4.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import n5_nrhs1 from './fixtures/n5_nrhs1.json' with { type: 'json' };
import n2_nrhs1 from './fixtures/n2_nrhs1.json' with { type: 'json' };

// VARIABLES //

const EPS = 2.220446049250313e-16;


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
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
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
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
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
* Asserts that an error-bound estimate agrees with the reference within a factor of 2.
*
* Error bounds and backward errors measure rounding error, so they inherit the
* summation-order differences of the JS kernels (ticket 0133) and are not
* bit-exact; a relative tolerance is too strict and max(|expected|, 1) checked
* nothing (ticket 0145). A factor of 2 still fails a wrong formula or scaling.
* A bound below eps is compared only as staying below eps.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {string} msg - assertion message
*/
function assertBoundClose( actual, expected, msg ) {
	// Below eps a bound measures a residual at rounding level, and its value is
	// noise: only its staying below eps carries meaning (ticket 0145).
	if ( Math.abs( expected ) < EPS ) {
		assert.ok( Math.abs( actual ) < EPS, msg + ': expected below eps (' + expected + '), got ' + actual );
		return;
	}
	assert.ok( actual / expected >= 0.5 && actual / expected <= 2.0, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that each error-bound estimate in an array agrees with the reference within a factor of 2 (tickets 0133, 0145).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertBoundsClose( actual, expected, msg ) {
	var i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertBoundClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'zptsvx: main export is a function', function t() {
	assert.strictEqual( typeof zptsvx, 'function' );
});

test( 'zptsvx: fact_n_4x4 - factor and solve N=4, NRHS=1', function t() {

	const tc = fact_n_4x4;
	const d = new Float64Array( [ 4.0, 5.0, 6.0, 7.0 ] );
	const e = new Complex128Array( [ 1.0, 0.5, 0.5, -0.3, 0.2, 0.1 ] );
	const df = new Float64Array( 4 );
	const ef = new Complex128Array( 3 );
	const b = new Complex128Array( [ 6.5, 4.0, 12.15, -4.55, 7.1, 3.25, -3.25, 7.0 ] );
	const x = new Complex128Array( 4 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 4 );
	const rwork = new Float64Array( 4 );
	const info = zptsvx( 'not-factored', 4, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 4, 0, x, 1, 4, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
	assertArrayClose( toArray( df ), tc.df, 1e-14, 'df' );
	assertArrayClose( toArray( reinterpret( ef, 0 ) ), tc.ef, 1e-14, 'ef' );
});

test( 'zptsvx: fact_n_3x3 - factor and solve N=3, NRHS=1', function t() {

	const tc = fact_n_3x3;
	const d = new Float64Array( [ 10.0, 10.0, 10.0 ] );
	const e = new Complex128Array( [ 1.0, 1.0, 1.0, -1.0 ] );
	const df = new Float64Array( 3 );
	const ef = new Complex128Array( 2 );
	const b = new Complex128Array( [ 12.0, 12.0, 24.0, -4.0, 32.0, -8.0 ] );
	const x = new Complex128Array( 3 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 3 );
	const rwork = new Float64Array( 3 );
	const info = zptsvx( 'not-factored', 3, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 3, 0, x, 1, 3, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'zptsvx: fact_f_4x4 - pre-factored, N=4, NRHS=1', function t() {

	const tc = fact_f_4x4;
	const d = new Float64Array( [ 4.0, 5.0, 6.0, 7.0 ] );
	const e = new Complex128Array( [ 1.0, 0.5, 0.5, -0.3, 0.2, 0.1 ] );
	const df = new Float64Array( [ 4.0, 5.0, 6.0, 7.0 ] );
	const ef = new Complex128Array( [ 1.0, 0.5, 0.5, -0.3, 0.2, 0.1 ] );
	zpttrf( 4, df, 1, 0, ef, 1, 0 );
	const b = new Complex128Array( [ 6.5, 4.0, 12.15, -4.55, 7.1, 3.25, -3.25, 7.0 ] );
	const x = new Complex128Array( 4 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 4 );
	const rwork = new Float64Array( 4 );
	const info = zptsvx( 'factored', 4, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 4, 0, x, 1, 4, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'zptsvx: n_zero - quick return for N=0', function t() {

	const tc = n_zero;
	const d = new Float64Array( 0 );
	const e = new Complex128Array( 0 );
	const df = new Float64Array( 0 );
	const ef = new Complex128Array( 0 );
	const b = new Complex128Array( 0 );
	const x = new Complex128Array( 0 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 1 );
	const rwork = new Float64Array( 1 );
	const info = zptsvx( 'not-factored', 0, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info );
});

test( 'zptsvx: n_one - N=1 scalar case', function t() {

	const tc = n_one;
	const d = new Float64Array( [ 4.0 ] );
	const e = new Complex128Array( 0 );
	const df = new Float64Array( 1 );
	const ef = new Complex128Array( 0 );
	const b = new Complex128Array( [ 8.0, 4.0 ] );
	const x = new Complex128Array( 1 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 1 );
	const rwork = new Float64Array( 1 );
	const info = zptsvx( 'not-factored', 1, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'zptsvx: not_posdef - not positive definite returns info > 0', function t() { // eslint-disable-line max-len

	const tc = not_posdef;
	const d = new Float64Array( [ 4.0, -1.0, 6.0 ] );
	const e = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0 ] );
	const df = new Float64Array( 3 );
	const ef = new Complex128Array( 2 );
	const b = new Complex128Array( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const x = new Complex128Array( 3 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 3 );
	const rwork = new Float64Array( 3 );
	const info = zptsvx( 'not-factored', 3, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 3, 0, x, 1, 3, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info );
	assert.strictEqual( rcond[ 0 ], tc.rcond );
});

test( 'zptsvx: multi_rhs - N=3, NRHS=2', function t() {

	const tc = multi_rhs;
	const d = new Float64Array( [ 10.0, 10.0, 10.0 ] );
	const e = new Complex128Array( [ 1.0, 1.0, 1.0, -1.0 ] );
	const df = new Float64Array( 3 );
	const ef = new Complex128Array( 2 );
	const b = new Complex128Array([
		11.0,
		11.0,
		12.0,
		-2.0,
		11.0,
		-9.0,
		22.0,
		4.0,
		34.0,
		2.0,
		42.0,
		-16.0
	]);
	const x = new Complex128Array( 6 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 2 );
	const berr = new Float64Array( 2 );
	const work = new Complex128Array( 3 );
	const rwork = new Float64Array( 3 );
	const info = zptsvx( 'not-factored', 3, 2, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 3, 0, x, 1, 3, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'zptsvx: n5_nrhs1 - larger system N=5, NRHS=1', function t() {

	const tc = n5_nrhs1;
	const d = new Float64Array( [ 10.0, 20.0, 30.0, 20.0, 10.0 ] );
	const e = new Complex128Array( [ 1.0, 0.5, 2.0, -1.0, 1.5, 0.5, 0.5, -0.5 ] );
	const df = new Float64Array( 5 );
	const ef = new Complex128Array( 4 );
	const b = new Complex128Array( [ 10.5, 1.5, 25.0, 17.5, 63.0, 2.0, 23.5, -21.5, 11.0, 0.0 ] ); // eslint-disable-line max-len
	const x = new Complex128Array( 5 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 5 );
	const rwork = new Float64Array( 5 );
	const info = zptsvx( 'not-factored', 5, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'zptsvx: n2_nrhs1 - N=2 system', function t() {

	const tc = n2_nrhs1;
	const d = new Float64Array( [ 4.0, 5.0 ] );
	const e = new Complex128Array( [ 1.0, 1.0 ] );
	const df = new Float64Array( 2 );
	const ef = new Complex128Array( 1 );
	const b = new Complex128Array( [ 7.0, 5.0, 12.0, -5.0 ] );
	const x = new Complex128Array( 2 );
	const rcond = new Float64Array( 1 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 2 );
	const rwork = new Float64Array( 2 );
	const info = zptsvx( 'not-factored', 2, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 2, 0, x, 1, 2, 0, rcond, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const xv = toArray( reinterpret( x, 0 ) );
	assert.strictEqual( info, tc.info );
	assertArrayClose( xv, tc.x, 1e-14, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertBoundsClose( toArray( ferr ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( berr ), tc.berr, 'berr' ); // tickets 0133, 0145
});
