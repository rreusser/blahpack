/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztbsv from './../lib/ztbsv.js';


// TESTS //

test( 'ztbsv is a function', function t() {
	assert.strictEqual( typeof ztbsv, 'function', 'is a function' );
});

test( 'ztbsv has expected arity', function t() {
	assert.strictEqual( ztbsv.length, 10, 'has expected arity' );
});

test( 'ztbsv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		ztbsv( 'invalid', 'upper', 'no-transpose', 'non-unit', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 1 );
	}, TypeError );
});

test( 'ztbsv throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		ztbsv( 'row-major', 'invalid', 'no-transpose', 'non-unit', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 1 );
	}, TypeError );
});

test( 'ztbsv throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		ztbsv( 'row-major', 'upper', 'invalid', 'non-unit', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 1 );
	}, TypeError );
});

test( 'ztbsv throws TypeError for invalid diag', function t() {
	assert.throws( function throws() {
		ztbsv( 'row-major', 'upper', 'no-transpose', 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 1 );
	}, TypeError );
});

test( 'ztbsv throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		ztbsv( 'row-major', 'upper', 'no-transpose', 'non-unit', -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 1 );
	}, RangeError );
});

test( 'ztbsv throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		ztbsv( 'row-major', 'upper', 'no-transpose', 'non-unit', new Float64Array( 4 ), -1, new Float64Array( 4 ), 2, 2, 1 );
	}, RangeError );
});

test( 'ztbsv: row-major band storage gives the column-major result', function t() {
	// Upper band, N = 3, K = 1: column-major (K+1)-by-N with LDA = 2, row-major the same band with LDA = N = 3
	const colA = new Complex128Array( [ 0.0, 0.0, 2.0, 1.0, 1.0, -1.0, 3.0, 0.5, 0.5, 2.0, 4.0, -1.0 ] );
	const rowA = new Complex128Array( [ 0.0, 0.0, 1.0, -1.0, 0.5, 2.0, 2.0, 1.0, 3.0, 0.5, 4.0, -1.0 ] );
	const xc = new Complex128Array( [ 1.0, 2.0, -1.0, 0.5, 3.0, 1.0 ] );
	const xr = new Complex128Array( [ 1.0, 2.0, -1.0, 0.5, 3.0, 1.0 ] );
	ztbsv( 'column-major', 'upper', 'no-transpose', 'non-unit', 3, 1, colA, 2, xc, 1 );
	ztbsv( 'row-major', 'upper', 'no-transpose', 'non-unit', 3, 1, rowA, 3, xr, 1 );
	assert.deepStrictEqual( reinterpret( xr, 0 ), reinterpret( xc, 0 ) );
});

test( 'ztbsv throws RangeError for a row-major LDA below N', function t() {
	assert.throws( function throws() {
		ztbsv( 'row-major', 'upper', 'no-transpose', 'non-unit', 3, 1, new Complex128Array( 9 ), 2, new Complex128Array( 3 ), 1 );
	}, RangeError );
});
