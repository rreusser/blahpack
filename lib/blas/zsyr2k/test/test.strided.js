/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zsyr2k from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import upper_trans from './fixtures/upper_trans.json' with { type: 'json' };
import lower_trans from './fixtures/lower_trans.json' with { type: 'json' };
import complex_alpha_beta from './fixtures/complex_alpha_beta.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import alpha_zero_beta_one from './fixtures/alpha_zero_beta_one.json' with { type: 'json' };
import lower_nonzero_beta from './fixtures/lower_nonzero_beta.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import skipUpperInf from './fixtures/skip_upper_inf.json' with { type: 'json' };
import skipLowerNan from './fixtures/skip_lower_nan.json' with { type: 'json' };
import skipLowerInfB from './fixtures/skip_lower_inf_b.json' with { type: 'json' };
import skipSignedZeroUpper from './fixtures/skip_signed_zero_upper.json' with { type: 'json' };
import skipSignedZeroLower from './fixtures/skip_signed_zero_lower.json' with { type: 'json' };
import skipAlphaInf from './fixtures/skip_alpha_inf.json' with { type: 'json' };
import roundoffUpperNoTrans from './fixtures/roundoff_upper_no_trans.json' with { type: 'json' };
import roundoffLowerNoTrans from './fixtures/roundoff_lower_no_trans.json' with { type: 'json' };
import roundoffUpperTrans from './fixtures/roundoff_upper_trans.json' with { type: 'json' };
import roundoffLowerTransBetaZero from './fixtures/roundoff_lower_trans_beta_zero.json' with { type: 'json' };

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
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Returns the non-dyadic inputs of the Fortran `roundoff_*` cases (`fill_roundoff`): 12 elements of `A` and `B`, 16 of `C`.
*
* @private
* @returns {Object} inputs
*/
function roundoffInputs() {
	const a = [];
	const b = [];
	const c = [];
	let k;
	for ( k = 1; k <= 12; k++ ) {
		a.push( ( k / 7.0 ) - 0.3, 0.45 - ( k / 11.0 ) );
		b.push( ( ( 13 - k ) / 9.0 ) - 0.6, ( k / 13.0 ) + 0.1 );
	}
	for ( k = 1; k <= 16; k++ ) {
		c.push( ( k / 3.0 ) - 2.0, 1.0 - ( k / 17.0 ) );
	}
	return {
		'A': new Complex128Array( a ),
		'B': new Complex128Array( b ),
		'C': new Complex128Array( c ),
		'alpha': new Complex128( 0.7, -0.3 ),
		'beta': new Complex128( 1.1, 0.2 )
	};
}

// Common input data matching Fortran test
// A: 3x2 column-major (for trans='no-transpose') or 3x2 as K=3, N=2 (for trans='transpose') // eslint-disable-line max-len
// a(1)=(1,0.5), a(2)=(2,-1), a(3)=(3,1), a(4)=(4,2), a(5)=(5,0), a(6)=(6,-0.5)
const A_data = [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ];
const B_data = [ 0.5, 1, 1.5, -0.5, 2.5, 0, 3, 1.5, 4, -1, 5, 0.5 ];

/**
* MakeA.
*
* @private
* @returns {*} result
*/
function makeA( ) {
	return new Complex128Array( A_data );
}
/**
* MakeB.
*
* @private
* @returns {*} result
*/
function makeB( ) {
	return new Complex128Array( B_data );
}

/**
* MakeC.
*
* @private
* @param {*} n - n
* @returns {*} result
*/
function makeC( n ) {
	return new Complex128Array( n * n );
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

test( 'zsyr2k: main export is a function', function t() {
	assert.strictEqual( typeof zsyr2k, 'function' );
});

test( 'zsyr2k: upper, no-transpose', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const tc = upper_no_trans;
	const A = makeA();
	const B = makeB();
	const C = makeC( 3 );
	zsyr2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: lower, no-transpose', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const tc = lower_no_trans;
	const A = makeA();
	const B = makeB();
	const C = makeC( 3 );
	zsyr2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: upper, transpose', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const tc = upper_trans;
	const A = makeA();
	const B = makeB();
	const C = makeC( 2 );

	// A is 3x2 col-major (LDA=3), trans='T' means C = alpha*A^T*B + alpha*B^T*A, N=2, K=3 // eslint-disable-line max-len
	zsyr2k( 'upper', 'transpose', 2, 3, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: lower, transpose', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const tc = lower_trans;
	const A = makeA();
	const B = makeB();
	const C = makeC( 2 );
	zsyr2k( 'lower', 'transpose', 2, 3, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: complex alpha and beta', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const beta = new Complex128( 0.5, -0.5 );
	const tc = complex_alpha_beta;
	const A = makeA();
	const B = makeB();
	const C = new Complex128Array([
		1.0,
		1.0,
		0.0,
		0.0,
		0.0,
		0.0,
		2.0,
		-1.0,
		0.5,
		0.5,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.0,
		3.0,
		-1.0
	]);
	zsyr2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: alpha=0 scales C by beta', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 2.0, 0.0 );
	const tc = alpha_zero;
	const A = makeA();
	const B = makeB();
	const C = new Complex128Array([
		1.0,
		2.0,
		3.0,
		4.0,
		5.0,
		6.0,
		7.0,
		8.0
	]);
	zsyr2k( 'upper', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: N=0 quick return', function t() {

	const C = new Complex128Array( [ 99.0, 0.0 ] );
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const result = zsyr2k( 'upper', 'no-transpose', 0, 2, alpha, A, 1, 1, 0, B, 1, 1, 0, beta, C, 1, 1, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
	const Cv = reinterpret( C, 0 );
	assert.strictEqual( Cv[ 0 ], 99.0 );
	assert.strictEqual( Cv[ 1 ], 0.0 );
});

test( 'zsyr2k: alpha=0, beta=0 zeros C', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_zero;
	const C = new Complex128Array([
		99.0,
		88.0,
		77.0,
		66.0,
		55.0,
		44.0,
		33.0,
		22.0
	]);
	const A = makeA();
	const B = makeB();
	zsyr2k( 'lower', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: alpha=0, beta=1 (no-op)', function t() {

	const tc = alpha_zero_beta_one;
	const C = new Complex128Array([
		42.0,
		13.0,
		7.0,
		8.0,
		9.0,
		10.0,
		11.0,
		12.0
	]);
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 1.0, 0.0 );
	const result = zsyr2k( 'lower', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: lower with nonzero beta', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.5, 0.0 );
	const tc = lower_nonzero_beta;
	const A = makeA();
	const B = makeB();
	const C = new Complex128Array([
		1.0,
		1.0,
		2.0,
		-1.0,
		0.5,
		0.5,
		0.0,
		0.0,
		0.0,
		2.0,
		3.0,
		-1.0,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.0
	]);
	zsyr2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: 1x1 scalar case', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const tc = scalar;
	const A = new Complex128Array( [ 3.0, 2.0 ] );
	const B = new Complex128Array( [ 1.0, -1.0 ] );
	const C = new Complex128Array( 1 );
	zsyr2k( 'upper', 'no-transpose', 1, 1, alpha, A, 1, 1, 0, B, 1, 1, 0, beta, C, 1, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyr2k: K=0 with alpha!=0 and beta=1 is quick return', function t() {

	const C = new Complex128Array( [ 42.0, 13.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0 ] );
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 1.0, 0.0 );
	const result = zsyr2k( 'upper', 'no-transpose', 2, 0, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
	const Cv = reinterpret( C, 0 );
	assert.strictEqual( Cv[ 0 ], 42.0 );
	assert.strictEqual( Cv[ 1 ], 13.0 );
});

test( 'zsyr2k: K=0 with beta!=1 scales C', function t() {

	const C = new Complex128Array( [ 2.0, 4.0, 1.0, 2.0, 3.0, 6.0, 8.0, 10.0 ] );
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.5, 0.0 );
	zsyr2k( 'upper', 'no-transpose', 2, 0, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 1.0, 1e-14, 'C[0,0] re' );
	assertClose( Cv[ 1 ], 2.0, 1e-14, 'C[0,0] im' );
	assertClose( Cv[ 4 ], 1.5, 1e-14, 'C[0,1] re' );
	assertClose( Cv[ 5 ], 3.0, 1e-14, 'C[0,1] im' );
	assertClose( Cv[ 6 ], 4.0, 1e-14, 'C[1,1] re' );
	assertClose( Cv[ 7 ], 5.0, 1e-14, 'C[1,1] im' );
});

test( 'zsyr2k: complex beta with alpha=0 (upper)', function t() {

	const C = new Complex128Array( [ 2.0, 3.0, 0.0, 0.0, 4.0, 5.0, 6.0, 7.0 ] );
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 1.0, 1.0 );
	zsyr2k( 'upper', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], -1.0, 1e-14, 'C[0,0] re' );
	assertClose( Cv[ 1 ], 5.0, 1e-14, 'C[0,0] im' );
	assertClose( Cv[ 4 ], -1.0, 1e-14, 'C[0,1] re' );
	assertClose( Cv[ 5 ], 9.0, 1e-14, 'C[0,1] im' );
	assertClose( Cv[ 6 ], -1.0, 1e-14, 'C[1,1] re' );
	assertClose( Cv[ 7 ], 13.0, 1e-14, 'C[1,1] im' );
});

test( 'zsyr2k: complex beta with alpha=0 (lower)', function t() {

	const C = new Complex128Array( [ 4.0, 2.0, 6.0, 8.0, 0.0, 0.0, 10.0, 12.0 ] );
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 0.5, -0.5 );
	zsyr2k( 'lower', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 3.0, 1e-14, 'C[0,0] re' );
	assertClose( Cv[ 1 ], -1.0, 1e-14, 'C[0,0] im' );
	assertClose( Cv[ 2 ], 7.0, 1e-14, 'C[1,0] re' );
	assertClose( Cv[ 3 ], 1.0, 1e-14, 'C[1,0] im' );
	assertClose( Cv[ 6 ], 11.0, 1e-14, 'C[1,1] re' );
	assertClose( Cv[ 7 ], 1.0, 1e-14, 'C[1,1] im' );
});

test( 'zsyr2k: upper, transpose with nonzero beta', function t() {

	const A = makeA();
	const B = makeB();
	const C = new Complex128Array( [ 10.0, 20.0, 0.0, 0.0, 30.0, 40.0, 50.0, 60.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.5, 0.0 );
	zsyr2k( 'upper', 'transpose', 2, 3, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 25.0, 1e-14, 'C[0,0] re' );
	assertClose( Cv[ 1 ], 12.5, 1e-14, 'C[0,0] im' );
	assertClose( Cv[ 4 ], 61.25, 1e-14, 'C[0,1] re' );
	assertClose( Cv[ 5 ], 24.75, 1e-14, 'C[0,1] im' );
	assertClose( Cv[ 6 ], 143.5, 1e-14, 'C[1,1] re' );
	assertClose( Cv[ 7 ], 45.0, 1e-14, 'C[1,1] im' );
});

test( 'zsyr2k: lower, transpose with nonzero beta', function t() {

	const A = makeA();
	const B = makeB();
	const C = new Complex128Array( [ 10.0, 20.0, 30.0, 40.0, 0.0, 0.0, 50.0, 60.0 ] );
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.5, 0.0 );
	zsyr2k( 'lower', 'transpose', 2, 3, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 25.0, 1e-14, 'C[0,0] re' );
	assertClose( Cv[ 1 ], 12.5, 1e-14, 'C[0,0] im' );
	assertClose( Cv[ 2 ], 61.25, 1e-14, 'C[1,0] re' );
	assertClose( Cv[ 3 ], 24.75, 1e-14, 'C[1,0] im' );
	assertClose( Cv[ 6 ], 143.5, 1e-14, 'C[1,1] re' );
	assertClose( Cv[ 7 ], 45.0, 1e-14, 'C[1,1] im' );
});

test( 'zsyr2k: alpha=0, beta=0 zeros upper C', function t() {

	const C = new Complex128Array([
		99.0,
		88.0,
		77.0,
		66.0,
		55.0,
		44.0,
		33.0,
		22.0
	]);
	const A = makeA();
	const B = makeB();
	const alpha = new Complex128( 0.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	zsyr2k( 'upper', 'no-transpose', 2, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, beta, C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 0.0, 1e-14, 'C[0,0] re' );
	assertClose( Cv[ 1 ], 0.0, 1e-14, 'C[0,0] im' );
	assertClose( Cv[ 4 ], 0.0, 1e-14, 'C[0,1] re' );
	assertClose( Cv[ 5 ], 0.0, 1e-14, 'C[0,1] im' );
	assertClose( Cv[ 6 ], 0.0, 1e-14, 'C[1,1] re' );
	assertClose( Cv[ 7 ], 0.0, 1e-14, 'C[1,1] im' );
});

test( 'zsyr2k: returns C', function t() {

	const A = makeA();
	const B = makeB();
	const C = makeC( 3 );
	const alpha = new Complex128( 1.0, 0.0 );
	const beta = new Complex128( 0.0, 0.0 );
	const result = zsyr2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 3, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
});


// ZERO SKIPS (ticket 0156) //

test( 'zsyr2k: skip_upper_inf (Inf in A(1,1); column 2 is skipped for L=1 (A(2,1) = 0 and B(2,1) = 0); A(2,2) = (0,1) is not zero)', function t() {
	const A = new Complex128Array( [ Infinity, 0, 0, 0, 1, 2, 1, 1, 0, 1, 2, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 1, -1, 0, 0, 1, 1 ] );
	const C = new Complex128Array( [ 0.5, -0.25, 1, -0.5, 1.5, -0.75, 2, -1, 2.5, -1.25, 3, -1.5, 3.5, -1.75, 4, -2, 4.5, -2.25 ] );
	zsyr2k( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0.5 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipUpperInf.C, 'C' );
});

test( 'zsyr2k: skip_lower_nan (NaN in A(3,2); column 1 is skipped for L=2 (A(1,2) = 0 and B(1,2) = 0))', function t() {
	const A = new Complex128Array( [ 1, 0, 1, -1, 2, 1, 0, 0, 0.5, 0, 1, NaN ] );
	const B = new Complex128Array( [ 0, 1, 1, 0, 1, 1, 0, 0, 2, 0, 0, 0 ] );
	const C = new Complex128Array( [ 0.25, 0.5, 0.5, 1, 0.75, 1.5, 1, 2, 1.25, 2.5, 1.5, 3, 1.75, 3.5, 2, 4, 2.25, 4.5 ] );
	zsyr2k( 'lower', 'no-transpose', 3, 2, new Complex128( 0.5, -1 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0.5, 0.5 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipLowerNan.C, 'C' );
});

test( 'zsyr2k: skip_lower_inf_b (Inf in B(3,1); column 1 is skipped for L=1 (A(1,1) = B(1,1) = 0); A(2,1) = 0 but B(2,1) = (0,1) is not)', function t() {
	const A = new Complex128Array( [ 0, 0, 1, 0, 0, 0, 1, 1, 2, 0, 0, 1 ] );
	const B = new Complex128Array( [ 0, 0, 0, 1, Infinity, 0, 1, 0, 0, 0, 1, 0 ] );
	const C = new Complex128Array( [ 0.5, 0.25, 1, 0.5, 1.5, 0.75, 2, 1, 2.5, 1.25, 3, 1.5, 3.5, 1.75, 4, 2, 4.5, 2.25 ] );
	zsyr2k( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipLowerInfB.C, 'C' );
});

test( 'zsyr2k: skip_signed_zero_upper (row 2 of A and B is zero, so column 2 of C keeps its -0 parts)', function t() {
	const A = new Complex128Array( [ 1, 0, -0.0, 0, 2, -1, 0, 1, 0, -0.0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 1, 0, -0.0, 1, 0, 2, 0, -0.0, -0.0, 0, -1 ] );
	const C = new Complex128Array( [ -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0 ] );
	zsyr2k( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipSignedZeroUpper.C, 'C' );
});

test( 'zsyr2k: skip_signed_zero_lower (row 1 of A and B is zero, so column 1 of C keeps its -0 parts)', function t() {
	const A = new Complex128Array( [ 0, -0.0, 1, 0, 2, 1, -0.0, 0, 1, -1, 0, 1 ] );
	const B = new Complex128Array( [ -0.0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 2, 2 ] );
	const C = new Complex128Array( [ -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0 ] );
	zsyr2k( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipSignedZeroLower.C, 'C' );
});

test( 'zsyr2k: skip_alpha_inf (no TEMP is formed for a zero A(J,L) and B(J,L))', function t() {
	const A = new Complex128Array( [ 1, 0, 0, 0, 2, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 1, 0 ] );
	const C = new Complex128Array( [ 0.5, 0.5, 1, 1, 1.5, 1.5, 2, 2, 2.5, 2.5, 3, 3, 3.5, 3.5, 4, 4, 4.5, 4.5 ] );
	zsyr2k( 'upper', 'no-transpose', 3, 1, new Complex128( Infinity, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipAlphaInf.C, 'C' );
});

test( 'zsyr2k: roundoff_upper_no_trans (C(I,J) = (C(I,J) + A(I,L)*TEMP1) + B(I,L)*TEMP2, left to right)', function t() {
	const r = roundoffInputs();
	zsyr2k( 'upper', 'no-transpose', 4, 3, r.alpha, r.A, 1, 4, 0, r.B, 1, 4, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffUpperNoTrans.C, 'C' );
});

test( 'zsyr2k: roundoff_lower_no_trans (C(I,J) = (C(I,J) + A(I,L)*TEMP1) + B(I,L)*TEMP2, left to right)', function t() {
	const r = roundoffInputs();
	zsyr2k( 'lower', 'no-transpose', 4, 3, r.alpha, r.A, 1, 4, 0, r.B, 1, 4, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffLowerNoTrans.C, 'C' );
});

test( 'zsyr2k: roundoff_upper_trans (C(I,J) = (BETA*C(I,J) + ALPHA*TEMP1) + ALPHA*TEMP2, left to right)', function t() {
	const r = roundoffInputs();
	zsyr2k( 'upper', 'transpose', 4, 3, r.alpha, r.A, 1, 3, 0, r.B, 1, 3, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffUpperTrans.C, 'C' );
});

test( 'zsyr2k: roundoff_lower_trans_beta_zero (C(I,J) = ALPHA*TEMP1 + ALPHA*TEMP2, each product formed whole)', function t() {
	const r = roundoffInputs();
	zsyr2k( 'lower', 'transpose', 4, 3, r.alpha, r.A, 1, 3, 0, r.B, 1, 3, 0, new Complex128( 0.0, 0.0 ), r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffLowerTransBetaZero.C, 'C' );
});
