/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpbtrf from './../../dpbtrf/lib/base.js';
import dpbtrs from './../../dpbtrs/lib/base.js';
import dpbrfs from './../lib/strided.js';
import dpbrfsMain from './../lib/index.js';

// FIXTURES //

import upper_kd1_3x3 from './fixtures/upper_kd1_3x3.json' with { type: 'json' };
import lower_kd1_3x3 from './fixtures/lower_kd1_3x3.json' with { type: 'json' };
import upper_kd2_3x3 from './fixtures/upper_kd2_3x3.json' with { type: 'json' };
import upper_kd1_nrhs2 from './fixtures/upper_kd1_nrhs2.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import lower_kd2_3x3 from './fixtures/lower_kd2_3x3.json' with { type: 'json' };

// VARIABLES //

const EPS = 2.220446049250313e-16;


// FUNCTIONS //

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
* Creates column-major band storage from specification.
*
* @private
* @param {number} ldab - leading dimension (kd+1)
* @param {number} n - number of columns
* @param {Array} entries - flat array in column-major order
* @returns {Float64Array} band storage
*/
function bandMatrix( ldab, n, entries ) {
	const out = new Float64Array( ldab * n );
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		out[ i ] = entries[ i ];
	}
	return out;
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

test( 'dpbrfs: main export is a function', function t() {
	assert.strictEqual( typeof dpbrfsMain, 'function' );
});

test( 'dpbrfs: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof dpbrfsMain.strided, 'function' );
});

test( 'dpbrfs: upper_kd1_3x3', function t() {
	let info;

	const tc = upper_kd1_3x3;
	const N = 3;
	const kd = 1;
	const nrhs = 1;
	const ldab = 2;
	const ab = bandMatrix( ldab, N, [
		0.0,
		4.0,   // col 1
		1.0,
		5.0,   // col 2
		1.0,
		6.0    // col 3
	]);
	const afb = new Float64Array( ab );
	info = dpbtrf( 'upper', N, kd, afb, 1, ldab, 0 );
	assert.equal( info, 0, 'dpbtrf should succeed' );
	const b = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const x = new Float64Array( b );
	info = dpbtrs( 'upper', N, kd, nrhs, afb, 1, ldab, 0, x, 1, N, 0 );
	assert.equal( info, 0, 'dpbtrs should succeed' );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IWORK = new Int32Array( N );
	info = dpbrfs( 'upper', N, kd, nrhs, ab, 1, ldab, 0, afb, 1, ldab, 0, b, 1, N, 0, x, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'dpbrfs: lower_kd1_3x3', function t() {
	let info;

	const tc = lower_kd1_3x3;
	const N = 3;
	const kd = 1;
	const nrhs = 1;
	const ldab = 2;
	const ab = bandMatrix( ldab, N, [
		4.0,
		1.0,   // col 1
		5.0,
		1.0,   // col 2
		6.0,
		0.0    // col 3
	]);
	const afb = new Float64Array( ab );
	info = dpbtrf( 'lower', N, kd, afb, 1, ldab, 0 );
	assert.equal( info, 0, 'dpbtrf should succeed' );
	const b = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const x = new Float64Array( b );
	info = dpbtrs( 'lower', N, kd, nrhs, afb, 1, ldab, 0, x, 1, N, 0 );
	assert.equal( info, 0, 'dpbtrs should succeed' );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IWORK = new Int32Array( N );
	info = dpbrfs( 'lower', N, kd, nrhs, ab, 1, ldab, 0, afb, 1, ldab, 0, b, 1, N, 0, x, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'dpbrfs: upper_kd2_3x3', function t() {
	let info;

	const tc = upper_kd2_3x3;
	const N = 3;
	const kd = 2;
	const nrhs = 1;
	const ldab = 3;
	const ab = bandMatrix( ldab, N, [
		0.0,
		0.0,
		10.0,       // col 1: diag only
		0.0,
		2.0,
		10.0,       // col 2: super1, diag
		1.0,
		3.0,
		10.0        // col 3: super2, super1, diag
	]);
	const afb = new Float64Array( ab );
	info = dpbtrf( 'upper', N, kd, afb, 1, ldab, 0 );
	assert.equal( info, 0, 'dpbtrf should succeed' );
	const b = new Float64Array( [ 5.0, 7.0, 9.0 ] );
	const x = new Float64Array( b );
	info = dpbtrs( 'upper', N, kd, nrhs, afb, 1, ldab, 0, x, 1, N, 0 );
	assert.equal( info, 0, 'dpbtrs should succeed' );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IWORK = new Int32Array( N );
	info = dpbrfs( 'upper', N, kd, nrhs, ab, 1, ldab, 0, afb, 1, ldab, 0, b, 1, N, 0, x, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'dpbrfs: upper_kd1_nrhs2', function t() {
	let info;

	const tc = upper_kd1_nrhs2;
	const N = 3;
	const kd = 1;
	const nrhs = 2;
	const ldab = 2;
	const ab = bandMatrix( ldab, N, [
		0.0,
		4.0,
		1.0,
		5.0,
		1.0,
		6.0
	]);
	const afb = new Float64Array( ab );
	info = dpbtrf( 'upper', N, kd, afb, 1, ldab, 0 );
	assert.equal( info, 0, 'dpbtrf should succeed' );
	const b = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
	const x = new Float64Array( b );
	info = dpbtrs( 'upper', N, kd, nrhs, afb, 1, ldab, 0, x, 1, N, 0 );
	assert.equal( info, 0, 'dpbtrs should succeed' );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IWORK = new Int32Array( N );
	info = dpbrfs( 'upper', N, kd, nrhs, ab, 1, ldab, 0, afb, 1, ldab, 0, b, 1, N, 0, x, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	const xarr = toArray( x );
	assertArrayClose( xarr, tc.x, 1e-14, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'dpbrfs: n_zero', function t() {

	const tc = n_zero;
	const FERR = new Float64Array( [ -1.0 ] );
	const BERR = new Float64Array( [ -1.0 ] );
	const WORK = new Float64Array( 3 );
	const IWORK = new Int32Array( 1 );
	const ab = new Float64Array( 1 );
	const afb = new Float64Array( 1 );
	const b = new Float64Array( 1 );
	const x = new Float64Array( 1 );
	const info = dpbrfs( 'upper', 0, 0, 1, ab, 1, 1, 0, afb, 1, 1, 0, b, 1, 1, 0, x, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assert.equal( FERR[ 0 ], tc.ferr[ 0 ], 'ferr' );
	assert.equal( BERR[ 0 ], tc.berr[ 0 ], 'berr' );
});

test( 'dpbrfs: n_one', function t() {
	let info;

	const tc = n_one;
	const N = 1;
	const kd = 0;
	const nrhs = 1;
	const ab = new Float64Array( [ 4.0 ] );
	const afb = new Float64Array( ab );
	info = dpbtrf( 'upper', N, kd, afb, 1, 1, 0 );
	assert.equal( info, 0, 'dpbtrf should succeed' );
	const b = new Float64Array( [ 8.0 ] );
	const x = new Float64Array( b );
	info = dpbtrs( 'upper', N, kd, nrhs, afb, 1, 1, 0, x, 1, N, 0 );
	assert.equal( info, 0, 'dpbtrs should succeed' );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IWORK = new Int32Array( N );
	info = dpbrfs( 'upper', N, kd, nrhs, ab, 1, 1, 0, afb, 1, 1, 0, b, 1, N, 0, x, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'dpbrfs: lower_kd2_3x3', function t() {
	let info;

	const tc = lower_kd2_3x3;
	const N = 3;
	const kd = 2;
	const nrhs = 1;
	const ldab = 3;
	const ab = bandMatrix( ldab, N, [
		10.0,
		2.0,
		1.0,   // col 1: diag, sub1, sub2
		10.0,
		3.0,
		0.0,   // col 2: diag, sub1
		10.0,
		0.0,
		0.0    // col 3: diag
	]);
	const afb = new Float64Array( ab );
	info = dpbtrf( 'lower', N, kd, afb, 1, ldab, 0 );
	assert.equal( info, 0, 'dpbtrf should succeed' );
	const b = new Float64Array( [ 5.0, 7.0, 9.0 ] );
	const x = new Float64Array( b );
	info = dpbtrs( 'lower', N, kd, nrhs, afb, 1, ldab, 0, x, 1, N, 0 );
	assert.equal( info, 0, 'dpbtrs should succeed' );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const WORK = new Float64Array( 3 * N );
	const IWORK = new Int32Array( N );
	info = dpbrfs( 'lower', N, kd, nrhs, ab, 1, ldab, 0, afb, 1, ldab, 0, b, 1, N, 0, x, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
	assertBoundsClose( toArray( FERR ), tc.ferr, 'ferr' ); // tickets 0133, 0145
	assertBoundsClose( toArray( BERR ), tc.berr, 'berr' ); // tickets 0133, 0145
});

test( 'dpbrfs: strided uplo validation', function t() {
	assert.throws( function f() {
		dpbrfsMain.strided( 'invalid', 3, 1, 1, new Float64Array( 6 ), 1, 2, 0, new Float64Array( 6 ), 1, 2, 0, new Float64Array( 3 ), 1, 3, 0, new Float64Array( 3 ), 1, 3, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 9 ), 1, 0, new Int32Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	}, /invalid argument/i );
});

test( 'dpbrfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i |X(i)| with LSTRES reset to zero first; since max(|X|) = 0.5*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.5, -0.25, 0.125 ];
	const bs = [ 1.75, -0.375, 0.25 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const AB = new Float64Array( [ 0, 4, 1, 4, 1, 4 ] );
	const AFB = new Float64Array( AB );
	dpbtrf( 'upper', 3, 1, AFB, 1, 2, 0 );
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
		info = dpbrfs( 'upper', 3, 1, 1, AB, 1, 2, 0, AFB, 1, 2, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});
