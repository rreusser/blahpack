/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztrsm from './../lib/index.js';
import { readdirSync, readFileSync } from 'node:fs';
import base from './../lib/strided.js';
import { assertReference, fromHex } from './../../../../test/harness/exact.js';

// FIXTURES //

import left_upper_notrans_nonunit from './fixtures/left_upper_notrans_nonunit.json' with { type: 'json' };
import left_upper_trans_nonunit from './fixtures/left_upper_trans_nonunit.json' with { type: 'json' };
import left_upper_conjtrans_nonunit from './fixtures/left_upper_conjtrans_nonunit.json' with { type: 'json' };
import left_lower_notrans_nonunit from './fixtures/left_lower_notrans_nonunit.json' with { type: 'json' };
import left_lower_trans_nonunit from './fixtures/left_lower_trans_nonunit.json' with { type: 'json' };
import left_lower_conjtrans_nonunit from './fixtures/left_lower_conjtrans_nonunit.json' with { type: 'json' };
import right_upper_notrans_nonunit from './fixtures/right_upper_notrans_nonunit.json' with { type: 'json' };
import right_upper_trans_nonunit from './fixtures/right_upper_trans_nonunit.json' with { type: 'json' };
import right_upper_conjtrans_nonunit from './fixtures/right_upper_conjtrans_nonunit.json' with { type: 'json' };
import right_lower_notrans_nonunit from './fixtures/right_lower_notrans_nonunit.json' with { type: 'json' };
import right_lower_trans_nonunit from './fixtures/right_lower_trans_nonunit.json' with { type: 'json' };
import right_lower_conjtrans_nonunit from './fixtures/right_lower_conjtrans_nonunit.json' with { type: 'json' };
import left_upper_notrans_unit from './fixtures/left_upper_notrans_unit.json' with { type: 'json' };
import left_upper_trans_unit from './fixtures/left_upper_trans_unit.json' with { type: 'json' };
import left_upper_conjtrans_unit from './fixtures/left_upper_conjtrans_unit.json' with { type: 'json' };
import left_lower_notrans_unit from './fixtures/left_lower_notrans_unit.json' with { type: 'json' };
import left_lower_trans_unit from './fixtures/left_lower_trans_unit.json' with { type: 'json' };
import left_lower_conjtrans_unit from './fixtures/left_lower_conjtrans_unit.json' with { type: 'json' };
import right_upper_notrans_unit from './fixtures/right_upper_notrans_unit.json' with { type: 'json' };
import right_upper_trans_unit from './fixtures/right_upper_trans_unit.json' with { type: 'json' };
import right_upper_conjtrans_unit from './fixtures/right_upper_conjtrans_unit.json' with { type: 'json' };
import right_lower_notrans_unit from './fixtures/right_lower_notrans_unit.json' with { type: 'json' };
import right_lower_trans_unit from './fixtures/right_lower_trans_unit.json' with { type: 'json' };
import right_lower_conjtrans_unit from './fixtures/right_lower_conjtrans_unit.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import complex_alpha from './fixtures/complex_alpha.json' with { type: 'json' };
import complex_alpha_nonidentity from './fixtures/complex_alpha_nonidentity.json' with { type: 'json' };
import _3x2_left_upper_notrans from './fixtures/3x2_left_upper_notrans.json' with { type: 'json' };
import right_upper_conjtrans_alpha from './fixtures/right_upper_conjtrans_alpha.json' with { type: 'json' };
import right_lower_trans_alpha from './fixtures/right_lower_trans_alpha.json' with { type: 'json' };
import right_upper_notrans_recip_odd_m from './fixtures/right_upper_notrans_recip_odd_m.json' with { type: 'json' };
// HELPERS //

function assertClose( actual, expected, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= 1e-14, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

/**
* Extract M x N complex matrix from interleaved flat array with given strides.
* Returns just the M*N complex values (2*M*N doubles) in column-major order.
*/
function extractCMatrix( arr, M, N, sb1, sb2, offsetB ) {
	const out = [];
	let ib, i, j;
	const v = reinterpret( arr, 0 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			ib = offsetB * 2 + 2 * ( i * sb1 + j * sb2 );
			out.push( v[ ib ] );
			out.push( v[ ib + 1 ] );
		}
	}
	return out;
}

/**
* Create upper triangular 2x2 complex A: [(2,1), (3,1); 0, (4,2)] col-major.
*/
function upperA() {
	return new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
}

/**
* Create lower triangular 2x2 complex A: [(2,1), 0; (3,1), (4,2)] col-major.
*/
function lowerA() {
	return new Complex128Array( [ 2, 1, 3, 1, 0, 0, 4, 2 ] );
}

/**
* Create standard 2x2 complex B: [(1,0),(0,1); (0,1),(1,0)] col-major.
*/
function stdB() {
	return new Complex128Array( [ 1, 0, 0, 1, 0, 1, 1, 0 ] );
}

/**
* Create unit-diagonal upper A (diagonal ignored): col-major [(99,99),0; (3,1),(99,99)].
*/
function upperUnitA() {
	return new Complex128Array( [ 99, 99, 0, 0, 3, 1, 99, 99 ] );
}

/**
* Create unit-diagonal lower A (diagonal ignored): col-major [(99,99),(3,1); 0,(99,99)].
*/
function lowerUnitA() {
	return new Complex128Array( [ 99, 99, 3, 1, 0, 0, 99, 99 ] );
}

// TESTS //

test( 'ztrsm: main export is a function', function t() {
	assert.strictEqual( typeof ztrsm, 'function' );
});

test( 'ztrsm: attached to the main export is an `strided` method', function t() {
	assert.strictEqual( typeof ztrsm.strided, 'function' );
});

// ========================================================================
// 12 tests: all side x uplo x trans combinations, non-unit diagonal
// ========================================================================

test( 'ztrsm: left, upper, no-transpose, non-unit', function t() {
	const tc = left_upper_notrans_nonunit;
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, transpose, non-unit', function t() {
	const tc = left_upper_trans_nonunit;
	const result = base( 'left', 'upper', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, conj-transpose, non-unit', function t() {
	const tc = left_upper_conjtrans_nonunit;
	const result = base( 'left', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, no-transpose, non-unit', function t() {
	const tc = left_lower_notrans_nonunit;
	const result = base( 'left', 'lower', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, transpose, non-unit', function t() {
	const tc = left_lower_trans_nonunit;
	const result = base( 'left', 'lower', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, conj-transpose, non-unit', function t() {
	const tc = left_lower_conjtrans_nonunit;
	const result = base( 'left', 'lower', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, no-transpose, non-unit', function t() {
	const tc = right_upper_notrans_nonunit;
	const result = base( 'right', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, transpose, non-unit', function t() {
	const tc = right_upper_trans_nonunit;
	const result = base( 'right', 'upper', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, conj-transpose, non-unit', function t() {
	const tc = right_upper_conjtrans_nonunit;
	const result = base( 'right', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, no-transpose, non-unit', function t() {
	const tc = right_lower_notrans_nonunit;
	const result = base( 'right', 'lower', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, transpose, non-unit', function t() {
	const tc = right_lower_trans_nonunit;
	const result = base( 'right', 'lower', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, conj-transpose, non-unit', function t() {
	const tc = right_lower_conjtrans_nonunit;
	const result = base( 'right', 'lower', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

// ========================================================================
// 12 tests: all side x uplo x trans combinations, unit diagonal
// ========================================================================

test( 'ztrsm: left, upper, no-transpose, unit', function t() {
	const tc = left_upper_notrans_unit;
	const result = base( 'left', 'upper', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, transpose, unit', function t() {
	const tc = left_upper_trans_unit;
	const result = base( 'left', 'upper', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, conj-transpose, unit', function t() {
	const tc = left_upper_conjtrans_unit;
	const result = base( 'left', 'upper', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, no-transpose, unit', function t() {
	const tc = left_lower_notrans_unit;
	const result = base( 'left', 'lower', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, transpose, unit', function t() {
	const tc = left_lower_trans_unit;
	const result = base( 'left', 'lower', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, conj-transpose, unit', function t() {
	const tc = left_lower_conjtrans_unit;
	const result = base( 'left', 'lower', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, no-transpose, unit', function t() {
	const tc = right_upper_notrans_unit;
	const result = base( 'right', 'upper', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, transpose, unit', function t() {
	const tc = right_upper_trans_unit;
	const result = base( 'right', 'upper', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, conj-transpose, unit', function t() {
	const tc = right_upper_conjtrans_unit;
	const result = base( 'right', 'upper', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, no-transpose, unit', function t() {
	const tc = right_lower_notrans_unit;
	const result = base( 'right', 'lower', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, transpose, unit', function t() {
	const tc = right_lower_trans_unit;
	const result = base( 'right', 'lower', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, conj-transpose, unit', function t() {
	const tc = right_lower_conjtrans_unit;
	const result = base( 'right', 'lower', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

// ========================================================================
// Edge case tests
// ========================================================================

test( 'ztrsm: alpha=0 zeros B', function t() {
	const tc = alpha_zero;
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 0, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: complex alpha=(0,1) with identity A', function t() {
	const tc = complex_alpha;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 2, 0, 0, 2 ] );
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 0, 1 ), A, 1, 2, 0, B, 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: complex alpha=(2,-1) with non-identity A', function t() {
	const tc = complex_alpha_nonidentity;
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 2, -1 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: M=0 quick return (B unchanged)', function t() {
	const B = new Complex128Array( [ 99, 99 ] );
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, B, 1, 1, 0 );
	assert.strictEqual( result, B );
	const v = reinterpret( B, 0 );
	assert.strictEqual( v[ 0 ], 99 );
	assert.strictEqual( v[ 1 ], 99 );
});

test( 'ztrsm: N=0 quick return (B unchanged)', function t() {
	const B = new Complex128Array( [ 99, 99 ] );
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 0, new Complex128( 1, 0 ), upperA(), 1, 2, 0, B, 1, 1, 0 );
	assert.strictEqual( result, B );
	const v = reinterpret( B, 0 );
	assert.strictEqual( v[ 0 ], 99 );
	assert.strictEqual( v[ 1 ], 99 );
});

test( 'ztrsm: 3x2 left, upper, no-transpose', function t() {
	const tc = _3x2_left_upper_notrans;
	// A 3x3 upper: [(1,1), (2,0), (0,1); 0, (3,-1), (1,2); 0, 0, (2,0)] col-major
	const A = new Complex128Array( [
		1, 1, 0, 0, 0, 0,   // col 0
		2, 0, 3, -1, 0, 0,  // col 1
		0, 1, 1, 2, 2, 0    // col 2
	] );
	const B = new Complex128Array( [
		1, 0, 0, 1, 2, -1,   // col 0
		-1, 1, 3, 0, 0, 0    // col 1
	] );
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0 );
	assertArrayClose( extractCMatrix( result, 3, 2, 1, 3, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, conj-transpose with complex alpha', function t() {
	const tc = right_upper_conjtrans_alpha;
	const result = base( 'right', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 2, -1 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, transpose with complex alpha', function t() {
	const tc = right_lower_trans_alpha;
	const result = base( 'right', 'lower', 'transpose', 'non-unit', 2, 2, new Complex128( 2, -1 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArrayClose( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right side multiplies every row by the reciprocal of the diagonal, as the reference does (odd M)', function t() {
	// The reference forms TEMP = ONE/A(J,J) and multiplies; the last row of an odd-M B must too (7*(1/3) and 7/3 differ in the last bit):
	const tc = right_upper_notrans_recip_odd_m;
	const A = new Complex128Array( [ 3, 0, 0, 0, 1, 1, 5, 0 ] );
	const B = new Complex128Array( [ 7, 5, 7, 11, 7, 5, 7, 13, 11, 7, 13, 7 ] );
	const result = base( 'right', 'upper', 'no-transpose', 'non-unit', 3, 2, new Complex128( 1, 0 ), A, 1, 2, 0, B, 1, 3, 0 );
	assert.deepStrictEqual( extractCMatrix( result, 3, 2, 1, 3, 0 ), tc.b );
});

test( 'ztrsm: returns the B array', function t() {
	const B = stdB();
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, B, 1, 2, 0 );
	assert.strictEqual( result, B );
});

// NDARRAY VALIDATION TESTS //

const strided = base;

test( 'strided: throws TypeError for invalid side', function t() {
	assert.throws( function f() {
		strided( 'invalid', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid uplo', function t() {
	assert.throws( function f() {
		strided( 'left', 'invalid', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid transa', function t() {
	assert.throws( function f() {
		strided( 'left', 'upper', 'invalid', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'invalid', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative M', function t() {
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', -1, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, -1, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	}, RangeError );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips an update whose multiplier is (0,0) (`IF (B(K,J).NE.ZERO)`
// on the left with no transpose, `IF (A(K,J).NE.ZERO)` on the right). A call
// that the skips can change (an Inf or NaN in alpha or in the part of A that
// is read, a (0,0) on a non-unit diagonal of a solve, or on the right a zero in
// A next to an Inf or NaN in B) runs the reference order with those skips, so
// it must match the Fortran fixtures bit for bit, signed zeros included. The
// b_inf left cases run the tiled path, which agrees with the reference except
// in rounding.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_RE = /^(nonfinite|zero_diag|b_inf|alpha_inf|diag_inf|diag_ninf)_(left|right)_(upper|lower)_([ntc])_([nu])$/;
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return ZS_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});
const ZS_TRANS = {
	'n': 'no-transpose',
	't': 'transpose',
	'c': 'conjugate-transpose'
};

// [ strideX1, strideX2, offsetX ] (complex elements) for a 5x5 matrix in a 27-element buffer:
const ZS_LAYOUTS = [
	[ 1, 5, 0 ],
	[ 5, 1, 0 ],
	[ -1, -5, 26 ],
	[ -5, 1, 22 ]
];

/**
* Returns the 5x5 A and B (column-major, interleaved) of the Fortran zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function zsMatrices( kind ) {
	const A = new Float64Array( 50 );
	const B = new Float64Array( 50 );
	const br = [
		0, -0, 0, 0, -0,
		1, -0, 0, 0, 0,
		-0, 2, 0, 1, 0,
		3, -1, 0.5, 2, -4,
		0, 0, -0, 0, 1
	];
	const strict = [
		[ 0, 1, 0, 0 ], [ 0, 2, 1.25, 0.625 ], [ 0, 3, 1.5, 0.75 ], [ 0, 4, -2, -1 ],
		[ 1, 2, 0.25, 0.125 ], [ 1, 3, 0, 0.75 ], [ 1, 4, -0.75, -0.375 ], [ 2, 3, 3, 1.5 ],
		[ 2, 4, -0.5, -0.25 ], [ 3, 4, 0, 0 ]
	];
	const diag = [ 2, 1, -1, 0.5, 4, -1, 0.5, 0.25, -3, 0 ];
	let re;
	let im;
	let i;
	let j;
	let k;
	for ( k = 0; k < strict.length; k++ ) {
		re = strict[ k ][ 2 ];
		im = strict[ k ][ 3 ];
		if ( kind === 'nonfinite' && k === 1 ) {
			re = Infinity;
			im = 1;
		} else if ( kind === 'nonfinite' && k === 6 ) {
			re = 0;
			im = NaN;
		}
		i = strict[ k ][ 0 ];
		j = strict[ k ][ 1 ];
		A[ 2 * ( i + ( 5 * j ) ) ] = re;
		A[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ] = im;
		A[ 2 * ( j + ( 5 * i ) ) ] = re;
		A[ ( 2 * ( j + ( 5 * i ) ) ) + 1 ] = im;
	}
	for ( k = 0; k < 5; k++ ) {
		A[ 12 * k ] = diag[ 2 * k ];
		A[ ( 12 * k ) + 1 ] = diag[ ( 2 * k ) + 1 ];
	}
	if ( kind === 'zero_diag' ) {
		A[ 12 ] = 0;
		A[ 13 ] = 0;
		A[ 36 ] = 0;
		A[ 37 ] = 0;
	} else if ( kind === 'diag_inf' ) {
		A[ 24 ] = Infinity;
		A[ 25 ] = 0;
	} else if ( kind === 'diag_ninf' ) {
		A[ 12 ] = -Infinity;
		A[ 13 ] = 1;
	}
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			re = br[ i + ( 5 * j ) ];
			B[ 2 * ( i + ( 5 * j ) ) ] = re;
			if ( re !== 0 ) {
				im = -0.25 * re;
			} else {
				im = ( ( i + j ) % 2 === 0 ) ? -0.0 : 0.0;
			}
			B[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ] = im;
		}
	}
	if ( kind === 'b_inf' ) {
		B[ 2 * 17 ] = Infinity;
		B[ ( 2 * 17 ) + 1 ] = 0;
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Copies a column-major interleaved 5x5 matrix into a NaN-poisoned 27-element complex buffer.
*
* @private
* @param {Float64Array} src - column-major interleaved source
* @param {Array} layout - strides and offset, in complex elements
* @param {Function} keep - predicate on (row, column): copy the entry, else poison it
* @returns {Complex128Array} buffer
*/
function zsPlace( src, layout, keep ) {
	const out = new Float64Array( 54 ).fill( NaN );
	let p;
	let i;
	let j;
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			if ( keep( i, j ) ) {
				p = 2 * ( layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) );
				out[ p ] = src[ 2 * ( i + ( 5 * j ) ) ];
				out[ p + 1 ] = src[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ];
			}
		}
	}
	return new Complex128Array( out.buffer );
}

/**
* Returns the alpha of a Fortran zero-skip case.
*
* @private
* @param {string} kind - case kind
* @param {string} diag - diagonal type
* @returns {Complex128} alpha
*/
function zsAlpha( kind, diag ) {
	if ( kind === 'alpha_inf' ) {
		return new Complex128( Infinity, 0.0 );
	}
	return ( diag === 'unit' ) ? new Complex128( -2.0, 0.5 ) : new Complex128( 1.0, 0.0 );
}

/**
* Asserts the tiled path's result: NaN and Inf where the reference has them, finite values to rounding.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} hex - expected bit patterns
* @param {string} msg - message
*/
function zsAssertClose( actual, hex, msg ) {
	let e;
	let i;
	assert.equal( actual.length, hex.length, msg + ': length mismatch' );
	for ( i = 0; i < hex.length; i++ ) {
		e = fromHex( hex[ i ] );
		if ( Number.isNaN( e ) || !Number.isFinite( e ) ) {
			assert.ok( Object.is( actual[ i ], e ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		} else {
			assert.ok( Math.abs( actual[ i ] - e ) <= 1.0e-9 * ( ( e === 0.0 ) ? 1.0 : Math.abs( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		}
	}
}

test( 'ztrsm: zero skips with non-finite values match the reference (ticket 0156)', function t() {
	const failed = [];
	let layout;
	let upper;
	let diag;
	let side;
	let out;
	let tc;
	let mt;
	let Bv;
	let m;
	let A;
	let B;
	let M;
	let N;
	let p;
	let i;
	let j;
	assert.ok( ZS_CASES.length >= 36, 'loaded the zero-skip fixtures' );
	for ( tc of ZS_CASES ) {
		m = ZS_RE.exec( tc.name );
		side = m[ 2 ];
		upper = ( m[ 3 ] === 'upper' );
		diag = ( m[ 5 ] === 'u' ) ? 'unit' : 'non-unit';
		M = ( side === 'left' ) ? 5 : 4;
		N = ( side === 'left' ) ? 4 : 5;
		mt = zsMatrices( m[ 1 ] );
		for ( layout of ZS_LAYOUTS ) {
			// Poison what the routine must not read: the other triangle, and the diagonal when unit.
			A = zsPlace( mt.A, layout, function keepA( r, c ) {
				if ( r === c ) {
					return diag === 'non-unit';
				}
				return ( upper ) ? ( r < c ) : ( r > c );
			});
			B = zsPlace( mt.B, layout, function keepB() {
				return true;
			});
			strided( side, m[ 3 ], ZS_TRANS[ m[ 4 ] ], diag, M, N, zsAlpha( m[ 1 ], diag ), A, layout[ 0 ], layout[ 1 ], layout[ 2 ], B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
			Bv = new Float64Array( B.buffer );
			out = new Float64Array( 50 );
			for ( j = 0; j < 5; j++ ) {
				for ( i = 0; i < 5; i++ ) {
					p = 2 * ( layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) );
					out[ 2 * ( i + ( 5 * j ) ) ] = Bv[ p ];
					out[ ( 2 * ( i + ( 5 * j ) ) ) + 1 ] = Bv[ p + 1 ];
				}
			}
			try {
				if ( m[ 1 ] === 'b_inf' && side === 'left' ) {
					zsAssertClose( out, tc.B, tc.name );
				} else {
					assertReference( out, tc.B, tc.name );
				}
			} catch ( err ) {
				failed.push( tc.name + ' (layout ' + layout.join( ',' ) + '): ' + err.message );
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every zero-skip case matches' );
});

const BIG_RE = /^big_(nonfinite|b_inf|diag_inf|diag_ninf|nonfinite_n[12]|b_inf_n[12]|zero_last|zero_first|zero_corner)_(left|right)_(upper|lower)_([ntc])_n$/;
const BIG_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return BIG_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

const ZERO_EDGE = {
	'zero_last': [ 15, 16 ],
	'zero_first': [ 0, 1 ],
	'zero_corner': [ 0, 16 ]
};

/**
* Returns the 17x17 A and B (column-major, interleaved) of the Fortran order-17 zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function bigMatrices( kind ) {
	const A = new Float64Array( 578 );
	const B = new Float64Array( 578 );
	let v;
	let p;
	let i;
	let j;
	for ( j = 1; j <= 17; j++ ) {
		for ( i = 1; i <= 17; i++ ) {
			p = 2 * ( i - 1 + ( 17 * ( j - 1 ) ) );
			if ( i === j ) {
				A[ p ] = 2 + ( i % 3 );
				A[ p + 1 ] = 1;
			} else {
				v = ( ( ( ( 3 * Math.min( i, j ) ) + ( 5 * Math.max( i, j ) ) ) % 7 ) - 3 ) / 16;
				if ( kind.startsWith( 'zero_' ) ) {
					v = 1 / ( 4 * ( i + j ) );
				}
				A[ p ] = v;
				A[ p + 1 ] = 0.5 * v;
			}
			v = ( ( i + ( 2 * j ) ) % 5 ) - 2;
			B[ p ] = v;
			B[ p + 1 ] = 0.5 * v;
		}
	}
	if ( kind.startsWith( 'nonfinite' ) ) {
		A[ 2 * ( 1 + ( 17 * 8 ) ) ] = Infinity;
		A[ ( 2 * ( 1 + ( 17 * 8 ) ) ) + 1 ] = 0;
		A[ 2 * ( 8 + ( 17 * 1 ) ) ] = Infinity;
		A[ ( 2 * ( 8 + ( 17 * 1 ) ) ) + 1 ] = 0;
		A[ 2 * ( 4 + ( 17 * 13 ) ) ] = 1;
		A[ ( 2 * ( 4 + ( 17 * 13 ) ) ) + 1 ] = NaN;
		A[ 2 * ( 13 + ( 17 * 4 ) ) ] = 1;
		A[ ( 2 * ( 13 + ( 17 * 4 ) ) ) + 1 ] = NaN;
	}
	for ( i = 0; i < 17; i++ ) {
		B[ 2 * i ] = ( i % 2 === 0 ) ? -0.0 : 0.0;
		B[ ( 2 * i ) + 1 ] = 0.0;
	}
	for ( i = 8; i < 17; i++ ) {
		B[ 2 * ( i + 17 ) ] = 0.0;
		B[ ( 2 * ( i + 17 ) ) + 1 ] = 0.0;
	}
	B[ 2 * ( 11 + 17 ) ] = -0.0;
	B[ ( 2 * ( 11 + 17 ) ) + 1 ] = -0.0;
	B[ 68 ] = 0.0;
	B[ 69 ] = 0.0;
	B[ 70 ] = 0.0;
	B[ 71 ] = -0.0;
	if ( kind === 'diag_inf' ) {
		A[ 2 * ( 8 + ( 17 * 8 ) ) ] = Infinity;
		A[ ( 2 * ( 8 + ( 17 * 8 ) ) ) + 1 ] = 0;
	} else if ( kind === 'diag_ninf' ) {
		A[ 2 * ( 15 + ( 17 * 15 ) ) ] = -Infinity;
		A[ ( 2 * ( 15 + ( 17 * 15 ) ) ) + 1 ] = 1;
	}
	if ( kind.startsWith( 'b_inf' ) ) {
		B[ 4 ] = Infinity;
		B[ 5 ] = 0.0;
	}
	if ( kind.startsWith( 'zero_' ) ) {
		// One zero in A's strict triangle at (p,q)/(q,p), (Inf,0) in row 0 of B's columns p and q:
		i = ZERO_EDGE[ kind ][ 0 ];
		j = ZERO_EDGE[ kind ][ 1 ];
		A.fill( 0.0, 2 * ( i + ( 17 * j ) ), ( 2 * ( i + ( 17 * j ) ) ) + 2 );
		A.fill( 0.0, 2 * ( j + ( 17 * i ) ), ( 2 * ( j + ( 17 * i ) ) ) + 2 );
		B[ 34 * i ] = Infinity;
		B[ ( 34 * i ) + 1 ] = 0.0;
		B[ 34 * j ] = Infinity;
		B[ ( 34 * j ) + 1 ] = 0.0;
	}
	return {
		'A': A,
		'B': B
	};
}

test( 'ztrsm: zero skips at order 17 match the reference (ticket 0156)', function t() {
	const failed = [];
	let rowMajor;
	let side;
	let out;
	let tc;
	let mt;
	let sa;
	let sb;
	let Av;
	let Bv;
	let m;
	let M;
	let N;
	let p;
	let q;
	let i;
	let j;
	assert.ok( BIG_CASES.length >= 16, 'loaded the order-17 zero-skip fixtures' );
	for ( tc of BIG_CASES ) {
		m = BIG_RE.exec( tc.name );
		side = m[ 2 ];
		M = ( side === 'left' ) ? 17 : 5;
		if ( side === 'left' ) {
			N = 5;
			if ( m[ 1 ].endsWith( '_n2' ) ) {
				N = 2;
			} else if ( m[ 1 ].endsWith( '_n1' ) ) {
				N = 1;
			}
		} else {
			N = 17;
		}
		for ( rowMajor of [ false, true ] ) {
			mt = bigMatrices( m[ 1 ] );
			sa = ( rowMajor ) ? [ 17, 1 ] : [ 1, 17 ];
			sb = ( rowMajor ) ? [ N, 1 ] : [ 1, M ];
			Av = new Float64Array( 578 );
			Bv = new Float64Array( 2 * M * N );
			for ( j = 0; j < 17; j++ ) {
				for ( i = 0; i < 17; i++ ) {
					p = 2 * ( ( i * sa[ 0 ] ) + ( j * sa[ 1 ] ) );
					Av[ p ] = mt.A[ 2 * ( i + ( 17 * j ) ) ];
					Av[ p + 1 ] = mt.A[ ( 2 * ( i + ( 17 * j ) ) ) + 1 ];
					if ( i < M && j < N ) {
						p = 2 * ( ( i * sb[ 0 ] ) + ( j * sb[ 1 ] ) );
						Bv[ p ] = mt.B[ 2 * ( i + ( 17 * j ) ) ];
						Bv[ p + 1 ] = mt.B[ ( 2 * ( i + ( 17 * j ) ) ) + 1 ];
					}
				}
			}
			strided( side, m[ 3 ], ZS_TRANS[ m[ 4 ] ], 'non-unit', M, N, new Complex128( 1.0, 0.0 ), new Complex128Array( Av.buffer ), sa[ 0 ], sa[ 1 ], 0, new Complex128Array( Bv.buffer ), sb[ 0 ], sb[ 1 ], 0 ); // eslint-disable-line max-len
			out = new Float64Array( 2 * M * N );
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < M; i++ ) {
					p = 2 * ( ( i * sb[ 0 ] ) + ( j * sb[ 1 ] ) );
					q = 2 * ( i + ( M * j ) );
					out[ q ] = Bv[ p ];
					out[ q + 1 ] = Bv[ p + 1 ];
				}
			}
			try {
				if ( m[ 1 ].startsWith( 'b_inf' ) && side === 'left' ) {
					zsAssertClose( out, tc.B, tc.name );
				} else {
					assertReference( out, tc.B, tc.name );
				}
			} catch ( err ) {
				failed.push( tc.name + ( ( rowMajor ) ? ' (row-major): ' : ' (column-major): ' ) + err.message );
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every order-17 zero-skip case matches' );
});

/**
* Solves with A stored in a padded buffer whose storage outside the referenced triangle holds `fill`.
*
* @private
* @param {string} side - operation side
* @param {string} uplo - triangle stored
* @param {string} transa - transpose operation
* @param {string} diag - diagonal type
* @param {boolean} rowMajor - whether A and B are row-major
* @param {number} fill - value of every unreferenced part of A's buffer
* @returns {Float64Array} solution (interleaved, as stored)
*/
function unreadSolve( side, uplo, transa, diag, rowMajor, fill ) {
	const M = ( side === 'left' ) ? 6 : 3;
	const N = ( side === 'left' ) ? 3 : 6;
	const na = ( side === 'left' ) ? M : N;
	const lda = na + 2;
	const oa = ( 2 * lda ) + 1;
	const Av = new Float64Array( 2 * ( oa + ( lda * ( na + 2 ) ) ) ).fill( fill );
	const Bv = new Float64Array( 2 * M * N );
	let seed = 12345;
	let p;
	let i;
	let j;

	/**
	* Returns a pseudo-random value in [-1, 1).
	*
	* @private
	* @returns {number} value
	*/
	function rnd() {
		seed = ( seed * 16807 ) % 2147483647;
		return ( 2.0 * ( seed / 2147483647 ) ) - 1.0;
	}
	for ( j = 0; j < na; j++ ) {
		for ( i = 0; i < na; i++ ) {
			if ( ( uplo === 'upper' && i < j ) || ( uplo === 'lower' && i > j ) || ( i === j && diag === 'non-unit' ) ) {
				p = 2 * ( oa + ( ( rowMajor ) ? ( ( i * lda ) + j ) : ( i + ( j * lda ) ) ) );
				Av[ p ] = ( i === j ) ? 2.0 + rnd() : rnd();
				Av[ p + 1 ] = rnd();
			}
		}
	}
	for ( i = 0; i < Bv.length; i++ ) {
		Bv[ i ] = rnd();
	}
	if ( rowMajor ) {
		strided( side, uplo, transa, diag, M, N, new Complex128( 1.0, 0.0 ), new Complex128Array( Av.buffer ), lda, 1, oa, new Complex128Array( Bv.buffer ), N, 1, 0 ); // eslint-disable-line max-len
	} else {
		strided( side, uplo, transa, diag, M, N, new Complex128( 1.0, 0.0 ), new Complex128Array( Av.buffer ), 1, lda, oa, new Complex128Array( Bv.buffer ), 1, M, 0 ); // eslint-disable-line max-len
	}
	return Bv;
}

test( 'ztrsm: the result does not depend on storage of A that is not referenced (ticket 0156)', function t() {
	// The scans that choose between the tiled path and the reference order
	// (ticket 0156) must read only the referenced triangle: an unreferenced
	// unit diagonal or padding that holds NaN, or (0,0), must give the same
	// bits as one that holds finite values.
	const failed = [];
	let rowMajor;
	let transa;
	let base0;
	let side;
	let uplo;
	let diag;
	let out;
	let fill;
	let i;
	for ( side of [ 'left', 'right' ] ) {
		for ( uplo of [ 'upper', 'lower' ] ) {
			for ( transa of [ 'no-transpose', 'transpose', 'conjugate-transpose' ] ) {
				for ( diag of [ 'non-unit', 'unit' ] ) {
					for ( rowMajor of [ false, true ] ) {
						base0 = unreadSolve( side, uplo, transa, diag, rowMajor, 0.75 );
						for ( i = 0; i < base0.length; i++ ) {
							assert.ok( Number.isFinite( base0[ i ] ), 'finite solution' );
						}
						for ( fill of [ NaN, 0.0 ] ) {
							out = unreadSolve( side, uplo, transa, diag, rowMajor, fill );
							for ( i = 0; i < out.length; i++ ) {
								if ( !Object.is( out[ i ], base0[ i ] ) ) {
									failed.push( side + ' ' + uplo + ' ' + transa + ' ' + diag + ( ( rowMajor ) ? ' row-major' : ' column-major' ) + ' fill ' + fill + ': [' + i + '] ' + out[ i ] + ' vs ' + base0[ i ] ); // eslint-disable-line max-len
									break;
								}
							}
						}
					}
				}
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'unreferenced storage of A does not change the result' );
});
