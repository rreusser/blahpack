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
import { assertReference, fromHex, toHex } from './../../../../test/harness/exact.js';
import cmplx from './../../../cmplx.js';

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

function assertSame( actual, expected, msg ) {
	// The fixtures print 17 significant digits, which round-trip: compare exactly, the sign of a zero included.
	assert.ok( Object.is( actual, expected ), msg + ': expected ' + expected + ', got ' + actual );
}

function assertArraySame( actual, expected, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertSame( actual[ i ], expected[ i ], msg + '[' + i + ']' );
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
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, transpose, non-unit', function t() {
	const tc = left_upper_trans_nonunit;
	const result = base( 'left', 'upper', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, conj-transpose, non-unit', function t() {
	const tc = left_upper_conjtrans_nonunit;
	const result = base( 'left', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, no-transpose, non-unit', function t() {
	const tc = left_lower_notrans_nonunit;
	const result = base( 'left', 'lower', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, transpose, non-unit', function t() {
	const tc = left_lower_trans_nonunit;
	const result = base( 'left', 'lower', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, conj-transpose, non-unit', function t() {
	const tc = left_lower_conjtrans_nonunit;
	const result = base( 'left', 'lower', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, no-transpose, non-unit', function t() {
	const tc = right_upper_notrans_nonunit;
	const result = base( 'right', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, transpose, non-unit', function t() {
	const tc = right_upper_trans_nonunit;
	const result = base( 'right', 'upper', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, conj-transpose, non-unit', function t() {
	const tc = right_upper_conjtrans_nonunit;
	const result = base( 'right', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, no-transpose, non-unit', function t() {
	const tc = right_lower_notrans_nonunit;
	const result = base( 'right', 'lower', 'no-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, transpose, non-unit', function t() {
	const tc = right_lower_trans_nonunit;
	const result = base( 'right', 'lower', 'transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, conj-transpose, non-unit', function t() {
	const tc = right_lower_conjtrans_nonunit;
	const result = base( 'right', 'lower', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 1, 0 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

// ========================================================================
// 12 tests: all side x uplo x trans combinations, unit diagonal
// ========================================================================

test( 'ztrsm: left, upper, no-transpose, unit', function t() {
	const tc = left_upper_notrans_unit;
	const result = base( 'left', 'upper', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, transpose, unit', function t() {
	const tc = left_upper_trans_unit;
	const result = base( 'left', 'upper', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, upper, conj-transpose, unit', function t() {
	const tc = left_upper_conjtrans_unit;
	const result = base( 'left', 'upper', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, no-transpose, unit', function t() {
	const tc = left_lower_notrans_unit;
	const result = base( 'left', 'lower', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, transpose, unit', function t() {
	const tc = left_lower_trans_unit;
	const result = base( 'left', 'lower', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: left, lower, conj-transpose, unit', function t() {
	const tc = left_lower_conjtrans_unit;
	const result = base( 'left', 'lower', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, no-transpose, unit', function t() {
	const tc = right_upper_notrans_unit;
	const result = base( 'right', 'upper', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, transpose, unit', function t() {
	const tc = right_upper_trans_unit;
	const result = base( 'right', 'upper', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, conj-transpose, unit', function t() {
	const tc = right_upper_conjtrans_unit;
	const result = base( 'right', 'upper', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), upperUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, no-transpose, unit', function t() {
	const tc = right_lower_notrans_unit;
	const result = base( 'right', 'lower', 'no-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, transpose, unit', function t() {
	const tc = right_lower_trans_unit;
	const result = base( 'right', 'lower', 'transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, conj-transpose, unit', function t() {
	const tc = right_lower_conjtrans_unit;
	const result = base( 'right', 'lower', 'conjugate-transpose', 'unit', 2, 2, new Complex128( 1, 0 ), lowerUnitA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

// ========================================================================
// Edge case tests
// ========================================================================

test( 'ztrsm: alpha=0 zeros B', function t() {
	const tc = alpha_zero;
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 0, 0 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: alpha=0 zeros B and writes nothing outside it', function t() {
	const tc = alpha_zero;
	const B = new Complex128Array( 12 );
	const Bv = reinterpret( B, 0 );
	let i;
	Bv.fill( 7.0 );
	base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 0, 0 ), upperA(), 1, 2, 0, B, 1, 3, 1 ); // eslint-disable-line max-len
	assertArraySame( extractCMatrix( B, 2, 2, 1, 3, 1 ), tc.b, 'b' );
	for ( i = 0; i < Bv.length; i++ ) {
		if ( i < 2 || ( i >= 6 && i < 8 ) || i >= 12 ) {
			assert.equal( Bv[ i ], 7.0, 'storage outside B, [' + i + ']' );
		}
	}
});

test( 'ztrsm: complex alpha=(0,1) with identity A', function t() {
	const tc = complex_alpha;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 1, 2, 0, 0, 2 ] );
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 0, 1 ), A, 1, 2, 0, B, 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: complex alpha=(2,-1) with non-identity A', function t() {
	const tc = complex_alpha_nonidentity;
	const result = base( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, new Complex128( 2, -1 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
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
	assertArraySame( extractCMatrix( result, 3, 2, 1, 3, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, upper, conj-transpose with complex alpha', function t() {
	const tc = right_upper_conjtrans_alpha;
	const result = base( 'right', 'upper', 'conjugate-transpose', 'non-unit', 2, 2, new Complex128( 2, -1 ), upperA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
});

test( 'ztrsm: right, lower, transpose with complex alpha', function t() {
	const tc = right_lower_trans_alpha;
	const result = base( 'right', 'lower', 'transpose', 'non-unit', 2, 2, new Complex128( 2, -1 ), lowerA(), 1, 2, 0, stdB(), 1, 2, 0 );
	assertArraySame( extractCMatrix( result, 2, 2, 1, 2, 0 ), tc.b, 'b' );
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
* Asserts the result of a branch that keeps the 2x2 tile's order (ticket 0133): NaN and Inf where the reference has them, finite values to rounding.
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
			assert.ok( Object.is( actual[ i ], e ), msg + '[' + i + ']: expected ' + e + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) );
		} else {
			assert.ok( Math.abs( actual[ i ] - e ) <= 1.0e-9 * ( ( e === 0.0 ) ? 1.0 : Math.abs( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) );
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
				if ( m[ 1 ] === 'b_inf' && side === 'left' && m[ 3 ] === 'lower' && m[ 4 ] !== 'n' ) {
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
				if ( m[ 1 ].startsWith( 'b_inf' ) && side === 'left' && m[ 3 ] === 'lower' && m[ 4 ] !== 'n' ) {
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


// REFERENCE ORDER (ticket 0133) //

const RO_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^reforder_/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

const RO_SIDE = {
	'L': 'left',
	'R': 'right'
};

const RO_UPLO = {
	'U': 'upper',
	'L': 'lower'
};

const RO_TRANS = {
	'N': 'no-transpose',
	'T': 'transpose',
	'C': 'conjugate-transpose'
};

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30), and with `zmode` 1 or 2 two in five values +-0.
*
* @private
* @param {NonNegativeInteger} n - number of doubles
* @param {Object} st - generator state (`st.seed` is updated)
* @param {integer} zmode - zero mode
* @returns {Float64Array} filled array
*/
function roFill( n, st, zmode ) {
	const out = new Float64Array( n );
	let s;
	let u;
	let k;
	for ( k = 0; k < n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		if ( zmode >= 1 && Math.floor( s / 5 ) % 5 < 2 ) {
			out[ k ] = ( s % 2 === 0 ) ? 0.0 : -0.0;
			continue;
		}
		switch ( Math.floor( s / 3 ) % 4 ) {
		case 0:
			out[ k ] = ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 );
			break;
		case 1:
			out[ k ] = 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) );
			break;
		case 2:
			out[ k ] = -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) );
			break;
		default:
			out[ k ] = u - 0.5;
		}
	}
	return out;
}

/**
* Returns the strides and offset (in complex elements) of an `R`-by-`Cc` matrix in a named layout, and the storage length it needs.
*
* @private
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (column-major, both dimensions reversed) or `'general'` (row stride 2, column stride `2R+3`, offset 1)
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} Cc - number of columns
* @returns {Object} `{ s1, s2, off, len }`
*/
function roLayout( layout, R, Cc ) {
	if ( layout === 'col' ) {
		return { 's1': 1, 's2': R, 'off': 0, 'len': R * Cc };
	}
	if ( layout === 'row' ) {
		return { 's1': Cc, 's2': 1, 'off': 0, 'len': R * Cc };
	}
	if ( layout === 'reversed' ) {
		return { 's1': -1, 's2': -R, 'off': ( R * Cc ) - 1, 'len': R * Cc };
	}
	if ( layout === 'front' ) {
		// Column-major after a matrix's worth of storage:
		return { 's1': 1, 's2': R, 'off': R * Cc, 'len': 2 * R * Cc };
	}
	return { 's1': 2, 's2': ( 2 * R ) + 3, 'off': 1, 'len': 2 + ( 2 * R ) + ( ( ( 2 * R ) + 3 ) * Cc ) };
}

/**
* Copies a logical column-major matrix (interleaved, leading dimension `ld`) into NaN-poisoned storage of a layout; entries for which `keep` is false are left NaN.
*
* @private
* @param {Float64Array} src - interleaved logical matrix
* @param {NonNegativeInteger} ld - leading dimension of `src` (in complex elements)
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} Cc - number of columns
* @param {Object} lay - layout from `roLayout`
* @param {Function} keep - `keep( i, j )` says whether entry `(i,j)` is stored
* @param {number} [pad=NaN] - value of the storage not stored
* @returns {Float64Array} storage
*/
function roEmbed( src, ld, R, Cc, lay, keep, pad ) {
	const out = new Float64Array( 2 * lay.len ).fill( ( pad === void 0 ) ? NaN : pad );
	let p;
	let q;
	let i;
	let j;
	for ( j = 0; j < Cc; j++ ) {
		for ( i = 0; i < R; i++ ) {
			if ( keep( i, j ) ) {
				p = 2 * ( lay.off + ( i * lay.s1 ) + ( j * lay.s2 ) );
				q = 2 * ( i + ( j * ld ) );
				out[ p ] = src[ q ];
				out[ p + 1 ] = src[ q + 1 ];
			}
		}
	}
	return out;
}

/**
* Generates a reference-order fixture's logical inputs as the Fortran program does: `A` (column-major, leading dimension `tc.lda`) and `B` (column-major, leading dimension `M`).
*
* @private
* @param {Object} tc - fixture
* @returns {Object} `{ A0, B0, K }`
*/
function roInputs( tc ) {
	const st = {
		'seed': tc.seed
	};
	const K = ( tc.side === 'L' ) ? tc.M : tc.N;
	const A0 = roFill( 2 * tc.lda * K, st, tc.zmode );
	const B0 = roFill( 2 * tc.M * tc.N, st, tc.zmode );
	let p;
	let i;
	let j;
	if ( tc.zmode === 2 ) {
		// Real data: every imaginary part +0.
		for ( i = 1; i < A0.length; i += 2 ) {
			A0[ i ] = 0.0;
		}
		for ( i = 1; i < B0.length; i += 2 ) {
			B0[ i ] = 0.0;
		}
	}
	for ( j = 0; j < K; j++ ) {
		for ( i = 0; i < tc.lda; i++ ) {
			p = 2 * ( i + ( j * tc.lda ) );
			if ( i === j ) {
				A0[ p ] = 8.0 + ( A0[ p ] * Math.pow( 2.0, -12 ) );
				if ( ( i + 1 ) % 2 === 0 ) {
					A0[ p ] = -A0[ p ];
				}
				A0[ p + 1 ] *= Math.pow( 2.0, -12 );
			} else {
				A0[ p ] *= Math.pow( 2.0, -10 );
				A0[ p + 1 ] *= Math.pow( 2.0, -10 );
			}
		}
	}
	if ( tc.A ) {
		assertReference( A0, tc.A, tc.name + ': generated A' );
		assertReference( B0, tc.B0, tc.name + ': generated B' );
	}
	return {
		'A0': A0,
		'B0': B0,
		'K': K
	};
}

/**
* Runs a reference-order fixture with `A` and `B` stored in a given layout and returns `B` as a logical column-major matrix.
*
* ## Notes
*
* -   `A`'s storage outside the referenced triangle (the other triangle, the diagonal when unit, and the padding) is
*     NaN; the padding of `B` must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - layout name (see `roLayout`)
* @param {number} [padA=NaN] - value of `A`'s storage outside the referenced triangle
* @returns {Float64Array} interleaved `B`
*/
function roRun( tc, layout, padA ) {
	const inp = roInputs( tc );
	const K = inp.K;
	const A0 = inp.A0;
	const B0 = inp.B0;
	const la = roLayout( layout, K, K );
	const lb = roLayout( layout, tc.M, tc.N );
	const out = new Float64Array( 2 * tc.M * tc.N );
	const inB = new Uint8Array( 2 * lb.len );
	let Bs;
	let As;
	let p;
	let i;
	let j;
	As = roEmbed( A0, tc.lda, K, K, la, function keepA( r, c ) {
		if ( r === c ) {
			return tc.diag === 'N';
		}
		return ( tc.uplo === 'U' ) ? ( r < c ) : ( r > c );
	}, padA );
	Bs = roEmbed( B0, tc.M, tc.M, tc.N, lb, function keepB() {
		return true;
	});
	strided( RO_SIDE[ tc.side ], RO_UPLO[ tc.uplo ], RO_TRANS[ tc.transa ], ( tc.diag === 'N' ) ? 'non-unit' : 'unit', tc.M, tc.N, new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ), new Complex128Array( As.buffer ), la.s1, la.s2, la.off, new Complex128Array( Bs.buffer ), lb.s1, lb.s2, lb.off ); // eslint-disable-line max-len
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = 2 * ( lb.off + ( i * lb.s1 ) + ( j * lb.s2 ) );
			out[ 2 * ( i + ( j * tc.M ) ) ] = Bs[ p ];
			out[ ( 2 * ( i + ( j * tc.M ) ) ) + 1 ] = Bs[ p + 1 ];
			inB[ p ] = 1;
			inB[ p + 1 ] = 1;
		}
	}
	for ( i = 0; i < Bs.length; i++ ) {
		if ( !inB[ i ] ) {
			assert.ok( Number.isNaN( Bs[ i ] ), tc.name + ' ' + layout + ': B storage outside the matrix, [' + i + ']' );
		}
	}
	return out;
}

/**
* Solves a reference-order fixture of a branch that keeps the 2x2 tile's order, (L,lower,T/C) or (R,lower,N), in that order, as documented in the module Notes.
*
* ## Notes
*
* -   Both fold to `T*Y = alpha*B'` with `T(i,k) = A(k,i)` (conjugated for `transa = 'C'`) upper triangular, `Y = X`
*     (left) or `X^T` (right), solved from the last row up. Rows `i0`, `i0+1` (for `i0 = K-2` down to `K mod 2`) of a
*     pair of columns: `c = sum T(i,l)*y(l)`, `l` ascending from `i0+2`, accumulated from zero; then
*     `y(i0+1) = (alpha*b - c)/T(i0+1,i0+1)` and `y(i0) = (alpha*b - c - T(i0,i0+1)*y(i0+1))/T(i0,i0)`. The odd top row,
*     and every row of an odd last column, starts from `alpha*b` and subtracts `T(i,l)*y(l)` for `l` ascending.
* -   On the right the diagonal division is a multiplication by the reciprocal, as in the reference; `alpha*b` is
*     formed unless `alpha = (1,0)` (on the left with a transpose, always).
*
* @private
* @param {Object} tc - fixture
* @returns {Float64Array} interleaved `X`, column-major
*/
function roTileOrder( tc ) {
	const inp = roInputs( tc );
	const left = ( tc.side === 'L' );
	const ar = fromHex( tc.alpha[ 0 ] );
	const ai = fromHex( tc.alpha[ 1 ] );
	const sB = ( left || ar !== 1.0 || ai !== 0.0 );
	const cs = ( tc.transa === 'C' ) ? -1.0 : 1.0;
	const K = inp.K;
	const NN = ( left ) ? tc.N : tc.M;
	const nb = NN - ( NN % 2 );
	const rem = K % 2;
	const Y = new Float64Array( 2 * tc.M * tc.N );
	const D = new Float64Array( 2 );
	let c0r;
	let c0i;
	let c1r;
	let c1i;
	let xr;
	let xi;
	let tr;
	let ti;
	let i0;
	let jj;
	let i;
	let l;

	function tre( i, k ) {
		return inp.A0[ 2 * ( k + ( i * tc.lda ) ) ];
	}
	function tim( i, k ) {
		return cs * inp.A0[ ( 2 * ( k + ( i * tc.lda ) ) ) + 1 ];
	}
	function yidx( i, j ) {
		return ( left ) ? 2 * ( i + ( j * tc.M ) ) : 2 * ( j + ( i * tc.M ) );
	}
	function bs( i, j ) {
		const br = inp.B0[ yidx( i, j ) ];
		const bi = inp.B0[ yidx( i, j ) + 1 ];
		if ( sB ) {
			return [ ( ar * br ) - ( ai * bi ), ( ar * bi ) + ( ai * br ) ];
		}
		return [ br, bi ];
	}
	function solve( i, vr, vi ) {
		if ( tc.diag === 'U' ) {
			return [ vr, vi ];
		}
		if ( left ) {
			cmplx.divTo( D, 0, vr, vi, tre( i, i ), tim( i, i ) );
			return [ D[ 0 ], D[ 1 ] ];
		}
		cmplx.divTo( D, 0, 1.0, 0.0, tre( i, i ), tim( i, i ) );
		return [ ( vr * D[ 0 ] ) - ( vi * D[ 1 ] ), ( vr * D[ 1 ] ) + ( vi * D[ 0 ] ) ];
	}
	function scalarRow( i, j ) {
		const b = bs( i, j );
		let x;
		tr = b[ 0 ];
		ti = b[ 1 ];
		for ( l = i + 1; l < K; l++ ) {
			xr = Y[ yidx( l, j ) ];
			xi = Y[ yidx( l, j ) + 1 ];
			tr -= ( tre( i, l ) * xr ) - ( tim( i, l ) * xi );
			ti -= ( tre( i, l ) * xi ) + ( tim( i, l ) * xr );
		}
		x = solve( i, tr, ti );
		Y[ yidx( i, j ) ] = x[ 0 ];
		Y[ yidx( i, j ) + 1 ] = x[ 1 ];
	}
	for ( jj = 0; jj < NN; jj++ ) {
		if ( jj >= nb ) {
			for ( i = K - 1; i >= 0; i-- ) {
				scalarRow( i, jj );
			}
			continue;
		}
		for ( i0 = K - 2; i0 >= rem; i0 -= 2 ) {
			c0r = 0.0;
			c0i = 0.0;
			c1r = 0.0;
			c1i = 0.0;
			for ( l = i0 + 2; l < K; l++ ) {
				xr = Y[ yidx( l, jj ) ];
				xi = Y[ yidx( l, jj ) + 1 ];
				c0r += ( tre( i0, l ) * xr ) - ( tim( i0, l ) * xi );
				c0i += ( tre( i0, l ) * xi ) + ( tim( i0, l ) * xr );
				c1r += ( tre( i0 + 1, l ) * xr ) - ( tim( i0 + 1, l ) * xi );
				c1i += ( tre( i0 + 1, l ) * xi ) + ( tim( i0 + 1, l ) * xr );
			}
			const b1 = bs( i0 + 1, jj );
			const x1 = solve( i0 + 1, b1[ 0 ] - c1r, b1[ 1 ] - c1i );
			const b0 = bs( i0, jj );
			const ur = tre( i0, i0 + 1 );
			const ui = tim( i0, i0 + 1 );
			const x0 = solve( i0, b0[ 0 ] - c0r - ( ( ur * x1[ 0 ] ) - ( ui * x1[ 1 ] ) ), b0[ 1 ] - c0i - ( ( ur * x1[ 1 ] ) + ( ui * x1[ 0 ] ) ) );
			Y[ yidx( i0 + 1, jj ) ] = x1[ 0 ];
			Y[ yidx( i0 + 1, jj ) + 1 ] = x1[ 1 ];
			Y[ yidx( i0, jj ) ] = x0[ 0 ];
			Y[ yidx( i0, jj ) + 1 ] = x0[ 1 ];
		}
		if ( rem ) {
			scalarRow( 0, jj );
		}
	}
	return Y;
}

/**
* Asserts doubles equal a fixture's bit patterns, the sign of a zero included, in both modes (no NaN expected).
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} hex - expected bit patterns
* @param {string} msg - message
*/
function assertSigned( actual, hex, msg ) {
	let i;
	assert.equal( actual.length, hex.length, msg + ': length mismatch' );
	for ( i = 0; i < hex.length; i++ ) {
		assert.ok( Object.is( actual[ i ], fromHex( hex[ i ] ) ), msg + '[' + i + ']: expected ' + fromHex( hex[ i ] ) + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) );
	}
}

/**
* Asserts that a result of a branch that keeps the 2x2 tile's order has the reference's zeros, signs included, and is within a relative 1e-13 of the largest entry of the reference's elsewhere.
*
* @private
* @param {Float64Array} actual - result
* @param {Object} tc - fixture
* @param {string} msg - message
*/
function assertOutward( actual, tc, msg ) {
	let scale = 0.0;
	let e;
	let i;
	assert.equal( actual.length, tc.B.length, msg + ': length mismatch' );
	for ( i = 0; i < tc.B.length; i++ ) {
		scale = Math.max( scale, Math.abs( fromHex( tc.B[ i ] ) ) );
	}
	for ( i = 0; i < tc.B.length; i++ ) {
		e = fromHex( tc.B[ i ] );
		if ( e === 0.0 ) {
			assert.ok( Object.is( actual[ i ], e ), msg + '[' + i + ']: expected ' + ( Object.is( e, -0.0 ) ? '-0' : '+0' ) + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) );
		} else {
			assert.ok( Math.abs( actual[ i ] - e ) <= 1.0e-13 * scale, msg + '[' + i + ']: expected ' + e + ', got ' + ( Object.is( actual[ i ], -0.0 ) ? '-0' : actual[ i ] ) );
		}
	}
}

/**
* Asserts that the reference-order fixtures selected by side and transpose give gfortran's bits in every layout.
*
* ## Notes
*
* -   (L,T/C,L) and (R,N,L) keep the 2x2 tile's order (ticket 0133; README Notes): their results must have the
*     reference's zeros, signs included, and be within a relative 1e-13 of the largest entry of the reference's
*     elsewhere (`assertOutward`); with no zero in the inputs, that order's bits (`roTileOrder`); and every layout
*     must give the column-major bits.
*
* @private
* @param {string} side - `'L'` or `'R'`
* @param {string} trans - transpose operations to include (e.g. `'N'` or `'TC'`)
*/
function roCheck( side, trans ) {
	const layouts = [ 'col', 'row', 'reversed', 'general' ];
	let count = 0;
	let outer;
	let base0;
	let out;
	let tc;
	let m;
	let i;
	for ( tc of RO_CASES ) {
		if ( tc.side !== side || trans.indexOf( tc.transa ) < 0 ) {
			continue;
		}
		count += 1;
		outer = ( tc.uplo === 'L' && ( tc.side === 'L' ) !== ( tc.transa === 'N' ) );
		if ( !outer ) {
			for ( m = 0; m < layouts.length; m++ ) {
				assertReference( roRun( tc, layouts[ m ] ), tc.B, tc.name + ' ' + layouts[ m ] );
			}
			continue;
		}
		base0 = roRun( tc, 'col' );
		if ( tc.zmode === 0 ) {
			assertSigned( base0, Array.from( roTileOrder( tc ), toHex ), tc.name + ': the 2x2 tile\'s order' );
		}
		assertOutward( base0, tc, tc.name );
		for ( m = 1; m < layouts.length; m++ ) {
			out = roRun( tc, layouts[ m ] );
			for ( i = 0; i < out.length; i++ ) {
				assert.ok( Object.is( out[ i ], base0[ i ] ), tc.name + ' ' + layouts[ m ] + '[' + i + ']: same bits as column-major' );
			}
		}
	}
	assert.ok( count >= 8, 'loaded the reference-order fixtures' );
}

test( 'ztrsm: left, no-transpose matches reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'L', 'N' );
});

test( 'ztrsm: left, transpose and conjugate-transpose match reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'L', 'TC' );
});

test( 'ztrsm: right, no-transpose matches reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'R', 'N' );
});

test( 'ztrsm: right, transpose and conjugate-transpose match reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'R', 'TC' );
});

test( 'ztrsm: with exact zeros in A and B, the signs of zero results are the reference\'s on every branch (its skips of a zero multiplier, its order)', function t() {
	let count = 0;
	let outer;
	let tc;
	let m;
	for ( tc of RO_CASES ) {
		if ( tc.zmode !== 1 && tc.zmode !== 2 ) {
			continue;
		}
		count += 1;
		outer = ( tc.uplo === 'L' && ( tc.side === 'L' ) !== ( tc.transa === 'N' ) );
		for ( m of [ 'col', 'row', 'reversed', 'general' ] ) {
			if ( outer ) {
				assertOutward( roRun( tc, m ), tc, tc.name + ' ' + m );
			} else {
				assertSigned( roRun( tc, m ), tc.B, tc.name + ' ' + m );
			}
		}
	}
	assert.ok( count >= 16, 'loaded the zero fixtures' );
});

test( 'ztrsm: with finite storage before and around A, reads only A\'s triangle (offsetA, reversed lower triangle)', function t() {
	let count = 0;
	let tc;
	for ( tc of RO_CASES ) {
		if ( tc.zmode !== 0 || ( tc.uplo === 'L' && ( tc.side === 'L' ) !== ( tc.transa === 'N' ) ) ) {
			continue;
		}
		count += 1;
		assertReference( roRun( tc, 'front', 0.5 ), tc.B, tc.name + ' front' );
	}
	assert.ok( count >= 30, 'loaded the reference-order fixtures' );
});

