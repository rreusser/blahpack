/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zsymm from './../lib/strided.js';

// FIXTURES //

import left_upper_basic from './fixtures/left_upper_basic.json' with { type: 'json' };
import left_lower_basic from './fixtures/left_lower_basic.json' with { type: 'json' };
import right_upper_basic from './fixtures/right_upper_basic.json' with { type: 'json' };
import right_lower_basic from './fixtures/right_lower_basic.json' with { type: 'json' };
import complex_alpha_beta from './fixtures/complex_alpha_beta.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import left_lower_nonzero_beta from './fixtures/left_lower_nonzero_beta.json' with { type: 'json' };
import right_upper_nonzero_beta from './fixtures/right_upper_nonzero_beta.json' with { type: 'json' };
import roundoffLeftUpper from './fixtures/roundoff_left_upper.json' with { type: 'json' };
import roundoffLeftLower from './fixtures/roundoff_left_lower.json' with { type: 'json' };
import roundoffRightUpper from './fixtures/roundoff_right_upper.json' with { type: 'json' };
import roundoffRightLower from './fixtures/roundoff_right_lower.json' with { type: 'json' };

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
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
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
* Returns the non-dyadic inputs of the Fortran `roundoff_*` cases (`fill_roundoff`): 16 elements each of `A`, `B` and `C`.
*
* @private
* @returns {Object} inputs
*/
function roundoffInputs() {
	const a = [];
	const b = [];
	const c = [];
	let k;
	for ( k = 1; k <= 16; k++ ) {
		a.push( ( k / 7.0 ) - 0.3, 0.45 - ( k / 11.0 ) );
		b.push( ( ( 17 - k ) / 9.0 ) - 0.6, ( k / 13.0 ) + 0.1 );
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

// TESTS //

test( 'zsymm: left_upper_basic', function t() {
	const tc = left_upper_basic;

	// A is 3x3 symmetric upper: A = [2+i 1+i 3-2i; * 4-i 2+i; * * 5+2i]
	const A = new Complex128Array([
		2,
		1,
		0,
		0,
		0,
		0,       // col 1: A(1,1)=2+i, A(2,1)=0, A(3,1)=0
		1,
		1,
		4,
		-1,
		0,
		0,      // col 2: A(1,2)=1+i, A(2,2)=4-i, A(3,2)=0
		3,
		-2,
		2,
		1,
		5,
		2       // col 3: A(1,3)=3-2i, A(2,3)=2+i, A(3,3)=5+2i
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,    // col 1
		4,
		2,
		5,
		0,
		6,
		-0.5     // col 2
	]);
	const C = new Complex128Array( 6 );

	zsymm( 'left', 'upper', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: left_lower_basic', function t() {
	const tc = left_lower_basic;

	// A is 3x3 symmetric lower (same matrix, NO conjugation in off-diag)
	const A = new Complex128Array([
		2,
		1,
		1,
		1,
		3,
		-2,      // col 1: A(1,1)=2+i, A(2,1)=1+i, A(3,1)=3-2i
		0,
		0,
		4,
		-1,
		2,
		1,      // col 2: A(1,2)=0, A(2,2)=4-i, A(3,2)=2+i
		0,
		0,
		0,
		0,
		5,
		2        // col 3: A(1,3)=0, A(2,3)=0, A(3,3)=5+2i
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array( 6 );

	zsymm( 'left', 'lower', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: right_upper_basic', function t() {
	const tc = right_upper_basic;
	const A = new Complex128Array([
		2,
		1,
		0,
		0,
		0,
		0,
		1,
		1,
		4,
		-1,
		0,
		0,
		3,
		-2,
		2,
		1,
		5,
		2
	]);

	// B is 2x3, LDB=2
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array( 6 );

	zsymm( 'right', 'upper', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: right_lower_basic', function t() {
	const tc = right_lower_basic;
	const A = new Complex128Array([
		2,
		1,
		1,
		1,
		3,
		-2,
		0,
		0,
		4,
		-1,
		2,
		1,
		0,
		0,
		0,
		0,
		5,
		2
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array( 6 );

	zsymm( 'right', 'lower', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: complex_alpha_beta', function t() {
	const tc = complex_alpha_beta;
	const A = new Complex128Array([
		2,
		1,
		0,
		0,
		0,
		0,
		1,
		1,
		4,
		-1,
		0,
		0,
		3,
		-2,
		2,
		1,
		5,
		2
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		1,
		0,
		0,
		2,
		3,
		-1
	]);

	zsymm( 'left', 'upper', 3, 2, new Complex128( 2, 1 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0.5, -0.5 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Complex128Array( 9 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array([
		1,
		2,
		3,
		4,
		5,
		6,
		7,
		8
	]);

	zsymm( 'left', 'upper', 2, 2, new Complex128( 0, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 2, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: m_zero', function t() {

	const tc = m_zero;
	const C = new Complex128Array( [ 99, 0 ] );
	zsymm( 'left', 'upper', 0, 2, new Complex128( 1, 0 ), new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	const v = reinterpret( C, 0 );
	assertClose( v[ 0 ], tc.C[ 0 ], 1e-14, 'C[0]' );
	assertClose( v[ 1 ], tc.C[ 1 ], 1e-14, 'C[1]' );
});

test( 'zsymm: n_zero', function t() {

	const tc = n_zero;
	const C = new Complex128Array( [ 99, 0 ] );
	zsymm( 'left', 'upper', 2, 0, new Complex128( 1, 0 ), new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const v = reinterpret( C, 0 );
	assertClose( v[ 0 ], tc.C[ 0 ], 1e-14, 'C[0]' );
	assertClose( v[ 1 ], tc.C[ 1 ], 1e-14, 'C[1]' );
});

test( 'zsymm: scalar', function t() {
	const tc = scalar;

	// A(1,1) = 3+i (complex diagonal), B(1,1) = 5+2i, alpha = 2+i
	const A = new Complex128Array( [ 3, 1 ] );
	const B = new Complex128Array( [ 5, 2 ] );
	const C = new Complex128Array( 1 );

	zsymm( 'left', 'upper', 1, 1, new Complex128( 2, 1 ), A, 1, 1, 0, B, 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: beta_zero', function t() {
	const tc = beta_zero;

	// A is 2x2 symmetric lower: A(1,1)=1+0.5i, A(2,1)=0, A(2,2)=1-0.5i
	const A = new Complex128Array([
		1,
		0.5,
		0,
		0,
		0,
		0,
		1,
		-0.5
	]);
	const B = new Complex128Array([
		2,
		1,
		3,
		-1,
		4,
		0.5,
		5,
		2
	]);
	const C = new Complex128Array([
		999,
		999,
		999,
		999,
		999,
		999,
		999,
		999
	]);

	zsymm( 'left', 'lower', 2, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: alpha_zero_beta_zero (zeros C)', function t() {
	const tc = alpha_zero_beta_zero;
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array([
		99,
		88,
		77,
		66,
		55,
		44,
		33,
		22
	]);

	zsymm( 'left', 'upper', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, B, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: left_lower_nonzero_beta', function t() {
	const tc = left_lower_nonzero_beta;
	const A = new Complex128Array([
		2,
		1,
		1,
		1,
		3,
		-2,
		0,
		0,
		4,
		-1,
		2,
		1,
		0,
		0,
		0,
		0,
		5,
		2
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		1,
		0,
		0,
		2,
		3,
		-1
	]);

	zsymm( 'left', 'lower', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, new Complex128( 0.5, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: right_upper_nonzero_beta', function t() {
	const tc = right_upper_nonzero_beta;
	const A = new Complex128Array([
		2,
		1,
		0,
		0,
		0,
		0,
		1,
		1,
		4,
		-1,
		0,
		0,
		3,
		-2,
		2,
		1,
		5,
		2
	]);
	const B = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		3,
		1,
		4,
		2,
		5,
		0,
		6,
		-0.5
	]);
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		1,
		0,
		0,
		2,
		3,
		-1
	]);

	zsymm( 'right', 'upper', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 2, 0, new Complex128( 0.5, 0.5 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsymm: roundoff_left_upper (C(I,J) = (BETA*C(I,J) + TEMP1*A(I,I)) + ALPHA*TEMP2, left to right)', function t() {
	const r = roundoffInputs();
	zsymm( 'left', 'upper', 3, 4, r.alpha, r.A, 1, 3, 0, r.B, 1, 3, 0, r.beta, r.C, 1, 3, 0 );
	assertReference( reinterpret( r.C, 0 ).subarray( 0, 24 ), roundoffLeftUpper.C, 'C' );
});

test( 'zsymm: roundoff_left_lower (C(I,J) = (BETA*C(I,J) + TEMP1*A(I,I)) + ALPHA*TEMP2, left to right)', function t() {
	const r = roundoffInputs();
	zsymm( 'left', 'lower', 3, 4, r.alpha, r.A, 1, 3, 0, r.B, 1, 3, 0, r.beta, r.C, 1, 3, 0 );
	assertReference( reinterpret( r.C, 0 ).subarray( 0, 24 ), roundoffLeftLower.C, 'C' );
});

test( 'zsymm: roundoff_right_upper (C(I,J) = BETA*C(I,J) + TEMP1*B(I,J), each product formed whole)', function t() {
	const r = roundoffInputs();
	zsymm( 'right', 'upper', 3, 4, r.alpha, r.A, 1, 4, 0, r.B, 1, 3, 0, r.beta, r.C, 1, 3, 0 );
	assertReference( reinterpret( r.C, 0 ).subarray( 0, 24 ), roundoffRightUpper.C, 'C' );
});

test( 'zsymm: roundoff_right_lower (C(I,J) = BETA*C(I,J) + TEMP1*B(I,J), each product formed whole)', function t() {
	const r = roundoffInputs();
	zsymm( 'right', 'lower', 3, 4, r.alpha, r.A, 1, 4, 0, r.B, 1, 3, 0, r.beta, r.C, 1, 3, 0 );
	assertReference( reinterpret( r.C, 0 ).subarray( 0, 24 ), roundoffRightLower.C, 'C' );
});
