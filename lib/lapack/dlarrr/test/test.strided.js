
/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlarrr from './../lib/strided.js';


// TESTS //

test( 'dlarrr is a function', function t() {
	assert.strictEqual( typeof dlarrr, 'function' );
});

test( 'dlarrr returns 0 for N <= 0', function t() {
	const d = new Float64Array( 0 );
	const e = new Float64Array( 0 );

	assert.strictEqual( dlarrr( 0, d, 1, 0, e, 1, 0 ), 0 );
	assert.strictEqual( dlarrr( -1, d, 1, 0, e, 1, 0 ), 0 );
});

test( 'dlarrr returns 0 for N = 1 (quick return)', function t() {
	const d = new Float64Array( [ 5.0 ] );
	const e = new Float64Array( 0 );

	assert.strictEqual( dlarrr( 1, d, 1, 0, e, 1, 0 ), 0 );
});

test( 'dlarrr returns 0 for a well-conditioned tridiagonal matrix', function t() {
	const d = new Float64Array( [ 4.0, 4.0, 4.0, 4.0, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );

	assert.strictEqual( dlarrr( 5, d, 1, 0, e, 1, 0 ), 0 );
});

test( 'dlarrr returns 1 for a matrix with a tiny diagonal element', function t() {
	const d = new Float64Array( [ 4.0, 1.0e-320, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );

	assert.strictEqual( dlarrr( 3, d, 1, 0, e, 1, 0 ), 1 );
});

test( 'dlarrr returns 1 when off-diagonal accumulation exceeds RELCOND', function t() {
	const d = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const e = new Float64Array( [ 0.99, 0.99, 0.99 ] );

	assert.strictEqual( dlarrr( 4, d, 1, 0, e, 1, 0 ), 1 );
});

test( 'dlarrr returns 0 for an identity-like matrix with small off-diagonal', function t() {
	const d = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const e = new Float64Array( [ 0.1, 0.1, 0.1 ] );

	assert.strictEqual( dlarrr( 4, d, 1, 0, e, 1, 0 ), 0 );
});

test( 'dlarrr supports strides and offsets', function t() {

	// Well-conditioned matrix embedded with stride 2 and offset 1
	const d = new Float64Array( [ 0.0, 4.0, 0.0, 4.0, 0.0, 4.0 ] );
	const e = new Float64Array( [ 0.0, 1.0, 0.0, 1.0 ] );

	assert.strictEqual( dlarrr( 3, d, 2, 1, e, 2, 1 ), 0 );
});

test( 'dlarrr supports negative strides', function t() {

	// Reversed order via negative stride
	const d = new Float64Array( [ 4.0, 4.0, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );

	assert.strictEqual( dlarrr( 3, d, -1, 2, e, -1, 1 ), 0 );
});

test( 'dlarrr returns 1 when first diagonal is tiny', function t() {
	const d = new Float64Array( [ 1.0e-320, 4.0, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );

	assert.strictEqual( dlarrr( 3, d, 1, 0, e, 1, 0 ), 1 );
});

test( 'dlarrr: |D(1)| between SAFMIN/EPS for EPS = DLAMCH(P) and DLAMCH(E) warrants relative accuracy (ticket 0089)', function t() {
	// Reference: EPS = DLAMCH('Precision') = 2^-52, SMLNUM = SAFMIN/EPS = 2^-970, RMIN = SQRT(SMLNUM) = 2^-485. With D(1) = 1.5*2^-970, SQRT(|D(1)|) >= RMIN, so YESREL stays true and INFO = 0. With EPS = 2^-53 instead, RMIN = 2^-484.5 > SQRT(|D(1)|) and INFO would be 1.
	const d = new Float64Array( [ 1.5 * Math.pow( 2.0, -970 ) ] );
	const e = new Float64Array( 1 );

	assert.strictEqual( dlarrr( 1, d, 1, 0, e, 1, 0 ), 0 );

	// Just below the reference threshold, relative accuracy is rejected:
	d[ 0 ] = 0.75 * Math.pow( 2.0, -970 );
	assert.strictEqual( dlarrr( 1, d, 1, 0, e, 1, 0 ), 1 );
});

test( 'dlarrr: the step-I bound sums E(I-1) with the previous step, not E(I) (ticket 0136)', function t() {
	// Reference DLARRR (test/fixtures/dlarrr.jsonl, last line): D = 1, E = [0.5, 0.6] gives OFFDIG + OFFDIG2 = 0.5 + 0.6 >= RELCOND at I = 3, so INFO = 1. Reading E(I) instead gives 0.6 + 0.0 and INFO = 0.
	const d = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const e = new Float64Array( [ 0.5, 0.6, 0.0 ] );
	assert.strictEqual( dlarrr( 3, d, 1, 0, e, 1, 0 ), 1 );

	// The same with strides and an offset:
	const ds = new Float64Array( [ 0.0, 1.0, 0.0, 1.0, 0.0, 1.0 ] );
	const es = new Float64Array( [ 0.0, 0.0, 0.5, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0 ] );
	assert.strictEqual( dlarrr( 3, ds, 2, 1, es, 3, 2 ), 1 );
});

test( 'dlarrr: comparisons exactly at their thresholds (ticket 0136)', function t() {
	// Reference DLARRR (test/fixtures/dlarrr.jsonl, last four lines). RMIN = SQRT(SAFMIN/EPS) = 2^-485, so |D(I)| = 2^-970 gives SQRT(|D(I)|) = RMIN, which is not below RMIN.
	const rmin2 = Math.pow( 2.0, -970 );
	let d = new Float64Array( [ rmin2 ] );
	let e = new Float64Array( 1 );
	assert.strictEqual( dlarrr( 1, d, 1, 0, e, 1, 0 ), 0, 'SQRT(|D(1)|) = RMIN' );

	d = new Float64Array( [ 1.0, rmin2 ] );
	e = new Float64Array( [ 0.0 ] );
	assert.strictEqual( dlarrr( 2, d, 1, 0, e, 1, 0 ), 0, 'SQRT(|D(2)|) = RMIN' );

	// OFFDIG + OFFDIG2 = 0.999 = RELCOND rejects relative accuracy:
	d = new Float64Array( [ 1.0, 1.0 ] );
	e = new Float64Array( [ 0.999 ] );
	assert.strictEqual( dlarrr( 2, d, 1, 0, e, 1, 0 ), 1, 'OFFDIG + OFFDIG2 = RELCOND' );

	// Only D(1:N) is read; a tiny D(N+1) in the array does not matter:
	d = new Float64Array( [ 1.0, 1.0, 1.0e-320 ] );
	e = new Float64Array( [ 0.1, 0.0 ] );
	assert.strictEqual( dlarrr( 2, d, 1, 0, e, 1, 0 ), 0, 'D(N+1) ignored' );
});
