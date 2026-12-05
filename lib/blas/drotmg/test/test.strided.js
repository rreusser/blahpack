/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import drotmg from './../lib/strided.js';

// FIXTURES //

import basic_q1_gt_q2 from './fixtures/basic_q1_gt_q2.json' with { type: 'json' };
import q2_gt_q1 from './fixtures/q2_gt_q1.json' with { type: 'json' };
import dd1_negative from './fixtures/dd1_negative.json' with { type: 'json' };
import dy1_zero from './fixtures/dy1_zero.json' with { type: 'json' };
import dd2_zero from './fixtures/dd2_zero.json' with { type: 'json' };
import q2_negative from './fixtures/q2_negative.json' with { type: 'json' };
import rescale_small from './fixtures/rescale_small.json' with { type: 'json' };
import rescale_large from './fixtures/rescale_large.json' with { type: 'json' };
import dd1_zero from './fixtures/dd1_zero.json' with { type: 'json' };
import dx1_zero from './fixtures/dx1_zero.json' with { type: 'json' };
import negative_dy1 from './fixtures/negative_dy1.json' with { type: 'json' };
import equal_d from './fixtures/equal_d.json' with { type: 'json' };
import rescale_dd2_small from './fixtures/rescale_dd2_small.json' with { type: 'json' };
import rescale_dd2_large from './fixtures/rescale_dd2_large.json' with { type: 'json' };
import rgamsq_dd1 from './fixtures/rgamsq_dd1.json' with { type: 'json' };
import gamsq_dd1 from './fixtures/gamsq_dd1.json' with { type: 'json' };
import rgamsq_dd2 from './fixtures/rgamsq_dd2.json' with { type: 'json' };
import gamsq_dd2 from './fixtures/gamsq_dd2.json' with { type: 'json' };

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
	let delta;
	if ( expected === 0.0 ) {
		delta = Math.abs( actual );
	} else {
		delta = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	}
	assert.ok( delta <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (delta=' + delta + ')' ); // eslint-disable-line max-len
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
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// TESTS //

test( 'drotmg: basic case |q1| > |q2| (flag=0)', function t() {

	const tc = basic_q1_gt_q2;
	const D = new Float64Array( [ 2.0, 1.0 ] );
	const x = new Float64Array( [ 3.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 4.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: |q2| > |q1| (flag=1)', function t() {

	const tc = q2_gt_q1;
	const D = new Float64Array( [ 1.0, 2.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 3.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: dd1 < 0 (error case, zeros everything)', function t() {

	const tc = dd1_negative;
	const D = new Float64Array( [ -1.0, 1.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: dy1 = 0 (quick return, flag=-2)', function t() {

	const tc = dy1_zero;
	const D = new Float64Array( [ 1.0, 1.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 0.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: dd2 = 0 (p2 = 0, quick return, flag=-2)', function t() {

	const tc = dd2_zero;
	const D = new Float64Array( [ 1.0, 0.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: q2 < 0 (negative definite, zeros everything)', function t() {

	const tc = q2_negative;
	const D = new Float64Array( [ 1.0, -1.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 2.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: rescaling (very small dd1)', function t() {

	const tc = rescale_small;
	const D = new Float64Array( [ 1.0e-10, 1.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: rescaling (very large dd1)', function t() {

	const tc = rescale_large;
	const D = new Float64Array( [ 1.0e10, 1.0 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: dd1 = 0 (degenerate, q1 = 0)', function t() {

	const tc = dd1_zero;
	const D = new Float64Array( [ 0.0, 3.0 ] );
	const x = new Float64Array( [ 5.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 4.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: dx1 = 0 (q1 = 0, swap)', function t() {

	const tc = dx1_zero;
	const D = new Float64Array( [ 2.0, 3.0 ] );
	const x = new Float64Array( [ 0.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 4.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: negative dy1', function t() {

	const tc = negative_dy1;
	const D = new Float64Array( [ 2.0, 1.0 ] );
	const x = new Float64Array( [ 5.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), -3.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: equal d values', function t() {

	const tc = equal_d;
	const D = new Float64Array( [ 1.0, 1.0 ] );
	const x = new Float64Array( [ 3.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 4.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: rescaling dd2 very small', function t() {

	const tc = rescale_dd2_small;
	const D = new Float64Array( [ 1.0, 1.0e-10 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0e5, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: rescaling dd2 very large', function t() {

	const tc = rescale_dd2_large;
	const D = new Float64Array( [ 1.0, 1.0e10 ] );
	const x = new Float64Array( [ 1.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0e-5, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 1 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 0 ], tc.dx1, 1e-14, 'dx1' );
	assertArrayClose( dparam, tc.dparam, 1e-14, 'dparam' );
});

test( 'drotmg: supports non-unit strides for D', function t() {

	const tc = basic_q1_gt_q2;

	// dd1=2, dd2=1 at positions 0 and 2 with stride 2
	const D = new Float64Array( [ 2.0, 99.0, 1.0 ] );
	const x = new Float64Array( [ 3.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 2, 3 ), x.subarray( 0, 1 ), 4.0, dparam, 1, 0 );

	assertClose( D[ 0 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 2 ], tc.dd2, 1e-14, 'dd2' );
	assert.equal( D[ 1 ], 99.0, 'gap element unchanged' );
});

test( 'drotmg: supports offsets for D and x1', function t() {

	const tc = basic_q1_gt_q2;

	// dd1=2 at index 1, dd2=1 at index 2 with stride 1
	const D = new Float64Array( [ 99.0, 2.0, 1.0 ] );
	const x = new Float64Array( [ 99.0, 3.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 1, 2 ), D.subarray( 2, 3 ), x.subarray( 1, 2 ), 4.0, dparam, 1, 0 );

	assertClose( D[ 1 ], tc.dd1, 1e-14, 'dd1' );
	assertClose( D[ 2 ], tc.dd2, 1e-14, 'dd2' );
	assertClose( x[ 1 ], tc.dx1, 1e-14, 'dx1' );
	assert.equal( D[ 0 ], 99.0, 'prefix element unchanged' );
	assert.equal( x[ 0 ], 99.0, 'prefix element unchanged' );
});

test( 'drotmg: supports non-unit stride for param', function t() {

	const tc = basic_q1_gt_q2;
	const D = new Float64Array( [ 2.0, 1.0 ] );
	const x = new Float64Array( [ 3.0 ] );
	const dparam = new Float64Array( 9 ); // 5 elements with stride 2

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 4.0, dparam, 2, 0 );

	assertClose( dparam[ 0 ], tc.dparam[ 0 ], 1e-14, 'dparam[0]' );
	assertClose( dparam[ 2 ], tc.dparam[ 1 ], 1e-14, 'dparam[1]' );
	assertClose( dparam[ 4 ], tc.dparam[ 2 ], 1e-14, 'dparam[2]' );
	assertClose( dparam[ 6 ], tc.dparam[ 3 ], 1e-14, 'dparam[3]' );
	assertClose( dparam[ 8 ], tc.dparam[ 4 ], 1e-14, 'dparam[4]' );
});

test( 'drotmg: dd1 equal to RGAMSQ is rescaled (DD1.LE.RGAMSQ)', function t() {
	// With dx1 = 0 the flag=1 branch has du = 1, so it swaps dd1 and dd2 exactly and the scaled value sits on the threshold:
	const tc = rgamsq_dd1;
	const D = new Float64Array( [ 1.0, 5.9604645e-8 ] );
	const x = new Float64Array( [ 0.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assert.equal( D[ 0 ], tc.dd1, 'dd1' );
	assert.equal( D[ 1 ], tc.dd2, 'dd2' );
	assert.equal( x[ 0 ], tc.dx1, 'dx1' );
	assert.deepEqual( Array.from( dparam ), tc.dparam, 'dparam' );
});

test( 'drotmg: dd1 equal to GAMSQ is rescaled (DD1.GE.GAMSQ)', function t() {
	// With dx1 = 0 the flag=1 branch has du = 1, so it swaps dd1 and dd2 exactly and the scaled value sits on the threshold:
	const tc = gamsq_dd1;
	const D = new Float64Array( [ 1.0, 16777216.0 ] );
	const x = new Float64Array( [ 0.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assert.equal( D[ 0 ], tc.dd1, 'dd1' );
	assert.equal( D[ 1 ], tc.dd2, 'dd2' );
	assert.equal( x[ 0 ], tc.dx1, 'dx1' );
	assert.deepEqual( Array.from( dparam ), tc.dparam, 'dparam' );
});

test( 'drotmg: dd2 equal to RGAMSQ is rescaled (DABS(DD2).LE.RGAMSQ)', function t() {
	// With dx1 = 0 the flag=1 branch has du = 1, so it swaps dd1 and dd2 exactly and the scaled value sits on the threshold:
	const tc = rgamsq_dd2;
	const D = new Float64Array( [ 5.9604645e-8, 1.0 ] );
	const x = new Float64Array( [ 0.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assert.equal( D[ 0 ], tc.dd1, 'dd1' );
	assert.equal( D[ 1 ], tc.dd2, 'dd2' );
	assert.equal( x[ 0 ], tc.dx1, 'dx1' );
	assert.deepEqual( Array.from( dparam ), tc.dparam, 'dparam' );
});

test( 'drotmg: dd2 equal to GAMSQ is rescaled (DABS(DD2).GE.GAMSQ)', function t() {
	// With dx1 = 0 the flag=1 branch has du = 1, so it swaps dd1 and dd2 exactly and the scaled value sits on the threshold:
	const tc = gamsq_dd2;
	const D = new Float64Array( [ 16777216.0, 1.0 ] );
	const x = new Float64Array( [ 0.0 ] );
	const dparam = new Float64Array( 5 );

	drotmg( D.subarray( 0, 1 ), D.subarray( 1, 2 ), x.subarray( 0, 1 ), 1.0, dparam, 1, 0 );

	assert.equal( D[ 0 ], tc.dd1, 'dd1' );
	assert.equal( D[ 1 ], tc.dd2, 'dd2' );
	assert.equal( x[ 0 ], tc.dx1, 'dx1' );
	assert.deepEqual( Array.from( dparam ), tc.dparam, 'dparam' );
});
