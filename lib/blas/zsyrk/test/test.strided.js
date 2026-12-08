/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zsyrk from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import upper_trans from './fixtures/upper_trans.json' with { type: 'json' };
import lower_trans from './fixtures/lower_trans.json' with { type: 'json' };
import complex_alpha_beta from './fixtures/complex_alpha_beta.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import alpha_zero_beta_one from './fixtures/alpha_zero_beta_one.json' with { type: 'json' };
import lower_nonzero_beta from './fixtures/lower_nonzero_beta.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import skipUpperInf from './fixtures/skip_upper_inf.json' with { type: 'json' };
import skipLowerNan from './fixtures/skip_lower_nan.json' with { type: 'json' };
import skipSignedZeroUpper from './fixtures/skip_signed_zero_upper.json' with { type: 'json' };
import skipSignedZeroLower from './fixtures/skip_signed_zero_lower.json' with { type: 'json' };
import skipAlphaInf from './fixtures/skip_alpha_inf.json' with { type: 'json' };
import roundoffUpperTrans from './fixtures/roundoff_upper_trans.json' with { type: 'json' };
import roundoffLowerTrans from './fixtures/roundoff_lower_trans.json' with { type: 'json' };
import roundoffUpperNoTrans from './fixtures/roundoff_upper_no_trans.json' with { type: 'json' };
import roundoffLowerNoTrans from './fixtures/roundoff_lower_no_trans.json' with { type: 'json' };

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
* Returns the non-dyadic inputs of the Fortran `roundoff_*` cases (`fill_roundoff`): 16 elements each of `A` and `C`.
*
* @private
* @returns {Object} inputs
*/
function roundoffInputs() {
	const a = [];
	const c = [];
	let k;
	for ( k = 1; k <= 16; k++ ) {
		a.push( ( k / 7.0 ) - 0.3, 0.45 - ( k / 11.0 ) );
		c.push( ( k / 3.0 ) - 2.0, 1.0 - ( k / 17.0 ) );
	}
	return {
		'A': new Complex128Array( a ),
		'C': new Complex128Array( c ),
		'alpha': new Complex128( 0.7, -0.3 ),
		'beta': new Complex128( 1.1, 0.2 )
	};
}

// TESTS //

test( 'zsyrk: main export is a function', function t() {
	assert.strictEqual( typeof zsyrk, 'function' );
});

test( 'zsyrk: upper_no_trans', function t() {
	const tc = upper_no_trans;

	// A is 3x2 complex (col-major: 3 rows, 2 cols), C is 3x3

	// a(1)=(1,0.5), a(2)=(2,-1), a(3)=(3,1), a(4)=(4,2), a(5)=(5,0), a(6)=(6,-0.5)
	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );
	const C = new Complex128Array( 9 ); // 3x3 zeroed
	zsyrk( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: lower_no_trans', function t() {
	const tc = lower_no_trans;
	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );
	const C = new Complex128Array( 9 );
	zsyrk( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: upper_trans', function t() {
	const tc = upper_trans;

	// A is 3x2 col-major, trans='T', so C is 2x2: C := alpha*A^T*A + beta*C
	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );
	const C = new Complex128Array( 4 ); // 2x2 zeroed
	zsyrk( 'upper', 'transpose', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: lower_trans', function t() {
	const tc = lower_trans;
	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );
	const C = new Complex128Array( 4 );
	zsyrk( 'lower', 'transpose', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: complex_alpha_beta', function t() {
	const tc = complex_alpha_beta;

	// alpha=(2,1), beta=(0.5,-0.5), uplo='U', trans='N', N=3, K=2
	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );

	// C initial: c(1)=(1,1), c(4)=(2,-1), c(5)=(0.5,0.5), c(8)=(1,0), c(9)=(3,-1), rest=0 // eslint-disable-line max-len

	// Column-major 3x3:

	// Col 0: (1,1), (0,0), (0,0)

	// Col 1: (2,-1), (0.5,0.5), (0,0)

	// Col 2: (1,0), (0,0), (3,-1)   -- wait, c(8) is col 2 row 1, c(9) is col 2 row 2 // eslint-disable-line max-len

	// Fortran 1-based: c(1)=col0,row0; c(2)=col0,row1; c(3)=col0,row2; c(4)=col1,row0; c(5)=col1,row1; c(6)=col1,row2; c(7)=col2,row0; c(8)=col2,row1; c(9)=col2,row2 // eslint-disable-line max-len

	// Fortran 1-based col-major 3x3:

	// c(1)=(1,1)->C[0,0], c(4)=(2,-1)->C[0,1], c(5)=(0.5,0.5)->C[1,1],

	// c(8)=(1,0)->C[1,2], c(9)=(3,-1)->C[2,2], rest=0
	const C = new Complex128Array([
		1,
		1,
		0,
		0,
		0,
		0,
		2,
		-1,
		0.5,
		0.5,
		0,
		0,
		0,
		0,
		1,
		0,
		3,
		-1
	]);
	zsyrk( 'upper', 'no-transpose', 3, 2, new Complex128( 2, 1 ), A, 1, 3, 0, new Complex128( 0.5, -0.5 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: alpha_zero (scale C by beta only)', function t() {
	const tc = alpha_zero;

	// alpha=0, beta=(2,0), uplo='U', trans='N', N=2, K=2

	// c(1)=(1,2), c(2)=(3,4), c(3)=(5,6), c(4)=(7,8)
	const A = new Complex128Array( 6 ); // doesn't matter
	const C = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8 ] );
	zsyrk( 'upper', 'no-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, new Complex128( 2, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: n_zero (quick return)', function t() {
	const tc = n_zero;
	const A = new Complex128Array( 2 );
	const C = new Complex128Array( [ 99, 0 ] );
	zsyrk( 'upper', 'no-transpose', 0, 2, new Complex128( 1, 0 ), A, 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len

	// C should be unchanged
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: alpha_zero_beta_zero (zero out upper)', function t() {
	const tc = alpha_zero_beta_zero;

	// alpha=0, beta=0, uplo='U', N=2, K=2

	// c(1)=(99,88), c(2)=(77,66), c(3)=(55,44), c(4)=(33,22)
	const A = new Complex128Array( 4 );
	const C = new Complex128Array( [ 99, 88, 77, 66, 55, 44, 33, 22 ] );
	zsyrk( 'upper', 'no-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: alpha_zero_beta_one (no-op, lower)', function t() {
	const tc = alpha_zero_beta_one;

	// alpha=0, beta=1, uplo='L', N=2, K=2
	const A = new Complex128Array( 4 );
	const C = new Complex128Array( [ 42, 13, 7, 8, 9, 10, 11, 12 ] );
	zsyrk( 'lower', 'no-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, new Complex128( 1, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: lower_nonzero_beta', function t() {
	const tc = lower_nonzero_beta;

	// alpha=1, beta=0.5, uplo='L', trans='N', N=3, K=2
	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );

	// c(1)=(1,1), c(2)=(2,-1), c(3)=(0.5,0.5), c(4)=0, c(5)=(0,2), c(6)=(3,-1), c(7)=0, c(8)=0, c(9)=(1,0) // eslint-disable-line max-len
	const C = new Complex128Array([
		1,
		1,
		2,
		-1,
		0.5,
		0.5,
		0,
		0,
		0,
		2,
		3,
		-1,
		0,
		0,
		0,
		0,
		1,
		0
	]);
	zsyrk( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0.5, 0 ), C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: scalar (1x1 case)', function t() {
	const tc = scalar;

	// a(1)=(3,2), alpha=(2,1), beta=0, N=1, K=1
	const A = new Complex128Array( [ 3, 2 ] );
	const C = new Complex128Array( 1 );
	zsyrk( 'upper', 'no-transpose', 1, 1, new Complex128( 2, 1 ), A, 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.C, 1e-14, 'C' );
});

test( 'zsyrk: returns C', function t() {

	const A = new Complex128Array( [ 1, 0, 2, 0 ] );
	const C = new Complex128Array( 1 );
	const ret = zsyrk( 'upper', 'no-transpose', 1, 2, new Complex128( 1, 0 ), A, 1, 1, 0, new Complex128( 0, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( ret, C );
});

test( 'zsyrk: K=0 with beta!=1 still scales C', function t() {

	const A = new Complex128Array( 0 );
	const C = new Complex128Array( [ 3, 4 ] );
	zsyrk( 'upper', 'no-transpose', 1, 0, new Complex128( 1, 0 ), A, 1, 1, 0, new Complex128( 2, 1 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 2.0, 1e-14, 'real' );
	assertClose( Cv[ 1 ], 11.0, 1e-14, 'imag' );
});

test( 'zsyrk: lower alpha_zero scaling', function t() {

	const A = new Complex128Array( 4 );
	const C = new Complex128Array( [ 2, 0, 4, 0, 6, 0, 8, 0 ] );
	zsyrk( 'lower', 'no-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, new Complex128( 0.5, 0.5 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 1.0, 1e-14, 'C00r' );
	assertClose( Cv[ 1 ], 1.0, 1e-14, 'C00i' );
	assertClose( Cv[ 2 ], 2.0, 1e-14, 'C10r' );
	assertClose( Cv[ 3 ], 2.0, 1e-14, 'C10i' );
	assertClose( Cv[ 6 ], 4.0, 1e-14, 'C11r' );
	assertClose( Cv[ 7 ], 4.0, 1e-14, 'C11i' );
});

test( 'zsyrk: lower alpha_zero beta_zero zeroes lower triangle', function t() {

	const A = new Complex128Array( 4 );
	const C = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8 ] );
	zsyrk( 'lower', 'no-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 0.0, 1e-14, 'C00r' );
	assertClose( Cv[ 1 ], 0.0, 1e-14, 'C00i' );
	assertClose( Cv[ 2 ], 0.0, 1e-14, 'C10r' );
	assertClose( Cv[ 3 ], 0.0, 1e-14, 'C10i' );
	assertClose( Cv[ 4 ], 5.0, 1e-14, 'C01r' );
	assertClose( Cv[ 5 ], 6.0, 1e-14, 'C01i' );
	assertClose( Cv[ 6 ], 0.0, 1e-14, 'C11r' );
	assertClose( Cv[ 7 ], 0.0, 1e-14, 'C11i' );
});

test( 'zsyrk: upper trans with nonzero beta', function t() {

	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );
	const C = new Complex128Array( [ 1, 1, 0, 0, 0, 0, 2, -1 ] );
	zsyrk( 'upper', 'transpose', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0.5, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 12.25, 1e-14, 'C00r' );
	assertClose( Cv[ 1 ], 3.5, 1e-14, 'C00i' );
	assertClose( Cv[ 4 ], 31.5, 1e-14, 'C01r' );
	assertClose( Cv[ 5 ], 3.5, 1e-14, 'C01i' );
	assertClose( Cv[ 6 ], 73.75, 1e-14, 'C11r' );
	assertClose( Cv[ 7 ], 9.5, 1e-14, 'C11i' );
});

test( 'zsyrk: lower trans with nonzero beta', function t() {

	const A = new Complex128Array( [ 1, 0.5, 2, -1, 3, 1, 4, 2, 5, 0, 6, -0.5 ] );
	const C = new Complex128Array( [ 1, 1, 0, 0, 0, 0, 2, -1 ] );
	zsyrk( 'lower', 'transpose', 2, 3, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 0.5, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 12.25, 1e-14, 'C00r' );
	assertClose( Cv[ 1 ], 3.5, 1e-14, 'C00i' );
	assertClose( Cv[ 2 ], 31.5, 1e-14, 'C10r' );
	assertClose( Cv[ 3 ], 3.5, 1e-14, 'C10i' );
	assertClose( Cv[ 6 ], 73.75, 1e-14, 'C11r' );
	assertClose( Cv[ 7 ], 9.5, 1e-14, 'C11i' );
});

test( 'zsyrk: complex alpha with transpose', function t() {

	const A = new Complex128Array( [ 1, 0, 0, 1, 2, 0, 0, 2 ] );
	const C = new Complex128Array( 4 );
	zsyrk( 'upper', 'transpose', 2, 2, new Complex128( 1, 1 ), A, 1, 2, 0, new Complex128( 0, 0 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 0.0, 1e-14, 'C00r' );
	assertClose( Cv[ 1 ], 0.0, 1e-14, 'C00i' );
	assertClose( Cv[ 4 ], 0.0, 1e-14, 'C01r' );
	assertClose( Cv[ 5 ], 0.0, 1e-14, 'C01i' );
	assertClose( Cv[ 6 ], 0.0, 1e-14, 'C11r' );
	assertClose( Cv[ 7 ], 0.0, 1e-14, 'C11i' );
});

test( 'zsyrk: K=0 alpha=1 beta=1 quick return', function t() {

	const A = new Complex128Array( 0 );
	const C = new Complex128Array( [ 5, 6 ] );
	zsyrk( 'upper', 'no-transpose', 1, 0, new Complex128( 1, 0 ), A, 1, 1, 0, new Complex128( 1, 0 ), C, 1, 1, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 5.0, 1e-14, 'real' );
	assertClose( Cv[ 1 ], 6.0, 1e-14, 'imag' );
});

test( 'zsyrk: complex beta scaling with alpha_zero lower', function t() {

	const A = new Complex128Array( 4 );
	const C = new Complex128Array( [ 1, 0, 0, 1, 2, 0, 3, 0 ] );
	zsyrk( 'lower', 'no-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, new Complex128( 1, 2 ), C, 1, 2, 0 ); // eslint-disable-line max-len
	const Cv = reinterpret( C, 0 );
	assertClose( Cv[ 0 ], 1.0, 1e-14, 'C00r' );
	assertClose( Cv[ 1 ], 2.0, 1e-14, 'C00i' );
	assertClose( Cv[ 2 ], -2.0, 1e-14, 'C10r' );
	assertClose( Cv[ 3 ], 1.0, 1e-14, 'C10i' );
	assertClose( Cv[ 6 ], 3.0, 1e-14, 'C11r' );
	assertClose( Cv[ 7 ], 6.0, 1e-14, 'C11i' );
});


// ZERO SKIPS (ticket 0156) //

test( 'zsyrk: skip_upper_inf (Inf in A(1,1); column 2 is skipped for L=1 (A(2,1) = 0); A(2,2) = (0,1) is not zero)', function t() {
	const A = new Complex128Array( [ Infinity, 0, 0, 0, 1, 2, 1, 1, 0, 1, 2, 0 ] );
	const C = new Complex128Array( [ 0.5, -0.25, 1, -0.5, 1.5, -0.75, 2, -1, 2.5, -1.25, 3, -1.5, 3.5, -1.75, 4, -2, 4.5, -2.25 ] );
	zsyrk( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0.5 ), A, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipUpperInf.C, 'C' );
});

test( 'zsyrk: skip_lower_nan (NaN in A(3,2); column 1 is skipped for L=2 (A(1,2) = 0))', function t() {
	const A = new Complex128Array( [ 1, 0, 1, -1, 2, 1, 0, 0, 0.5, 0, 1, NaN ] );
	const C = new Complex128Array( [ 0.25, 0.5, 0.5, 1, 0.75, 1.5, 1, 2, 1.25, 2.5, 1.5, 3, 1.75, 3.5, 2, 4, 2.25, 4.5 ] );
	zsyrk( 'lower', 'no-transpose', 3, 2, new Complex128( 0.5, -1 ), A, 1, 3, 0, new Complex128( 0.5, 0.5 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipLowerNan.C, 'C' );
});

test( 'zsyrk: skip_signed_zero_upper (row 2 of A is zero, so column 2 of C keeps its -0 parts)', function t() {
	const A = new Complex128Array( [ 1, 0, -0.0, 0, 2, -1, 0, 1, 0, -0.0, 1, 0 ] );
	const C = new Complex128Array( [ -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0 ] );
	zsyrk( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipSignedZeroUpper.C, 'C' );
});

test( 'zsyrk: skip_signed_zero_lower (row 1 of A is zero, so column 1 of C keeps its -0 parts)', function t() {
	const A = new Complex128Array( [ 0, -0.0, 1, 0, 2, 1, -0.0, 0, 1, -1, 0, 1 ] );
	const C = new Complex128Array( [ -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0 ] );
	zsyrk( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipSignedZeroLower.C, 'C' );
});

test( 'zsyrk: skip_alpha_inf (no TEMP is formed for a zero A(J,L))', function t() {
	const A = new Complex128Array( [ 1, 0, 0, 0, 2, 0 ] );
	const C = new Complex128Array( [ 0.5, 0.5, 1, 1, 1.5, 1.5, 2, 2, 2.5, 2.5, 3, 3, 3.5, 3.5, 4, 4, 4.5, 4.5 ] );
	zsyrk( 'upper', 'no-transpose', 3, 1, new Complex128( Infinity, 0 ), A, 1, 3, 0, new Complex128( 1, 0 ), C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipAlphaInf.C, 'C' );
});

test( 'zsyrk: roundoff_upper_trans (C(I,J) = ALPHA*TEMP + BETA*C(I,J), each product formed whole)', function t() {
	const r = roundoffInputs();
	zsyrk( 'upper', 'transpose', 4, 3, r.alpha, r.A, 1, 3, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffUpperTrans.C, 'C' );
});

test( 'zsyrk: roundoff_lower_trans (C(I,J) = ALPHA*TEMP + BETA*C(I,J), each product formed whole)', function t() {
	const r = roundoffInputs();
	zsyrk( 'lower', 'transpose', 4, 3, r.alpha, r.A, 1, 3, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffLowerTrans.C, 'C' );
});

test( 'zsyrk: roundoff_upper_no_trans (C(I,J) = BETA*C(I,J), then C(I,J) = C(I,J) + TEMP*A(I,L))', function t() {
	const r = roundoffInputs();
	zsyrk( 'upper', 'no-transpose', 4, 3, r.alpha, r.A, 1, 4, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffUpperNoTrans.C, 'C' );
});

test( 'zsyrk: roundoff_lower_no_trans (C(I,J) = BETA*C(I,J), then C(I,J) = C(I,J) + TEMP*A(I,L))', function t() {
	const r = roundoffInputs();
	zsyrk( 'lower', 'no-transpose', 4, 3, r.alpha, r.A, 1, 4, 0, r.beta, r.C, 1, 4, 0 );
	assertReference( reinterpret( r.C, 0 ), roundoffLowerNoTrans.C, 'C' );
});
