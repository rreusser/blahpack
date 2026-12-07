/* eslint-disable no-restricted-syntax, max-len, max-statements-per-line */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlatbs from './../lib/strided.js';

// FIXTURES //

import upper_notrans_nonunit_4x4 from './fixtures/upper_notrans_nonunit_4x4.json' with { type: 'json' };
import lower_notrans_nonunit_4x4 from './fixtures/lower_notrans_nonunit_4x4.json' with { type: 'json' };
import upper_conjtrans_nonunit_4x4 from './fixtures/upper_conjtrans_nonunit_4x4.json' with { type: 'json' };
import upper_trans_nonunit_4x4 from './fixtures/upper_trans_nonunit_4x4.json' with { type: 'json' };
import lower_notrans_unit_4x4 from './fixtures/lower_notrans_unit_4x4.json' with { type: 'json' };
import n0 from './fixtures/n0.json' with { type: 'json' };
import n1_upper from './fixtures/n1_upper.json' with { type: 'json' };
import lower_conjtrans_nonunit_4x4 from './fixtures/lower_conjtrans_nonunit_4x4.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import battery from './fixtures/battery.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };


// VARIABLES //

const TOL = 1e-9;
const BIG_SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM
const TRANS_NAMES = {
	'N': 'no-transpose',
	'T': 'transpose',
	'C': 'conjugate-transpose'
};


// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

function allFinite( arr ) {
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		if ( !isFinite( arr[ i ] ) ) {
			return false;
		}
	}
	return true;
}

function setZ( ABv, ldab, row, col, re, im ) {
	ABv[ ((col * ldab) + row) * 2 ] = re;
	ABv[ (((col * ldab) + row) * 2) + 1 ] = im;
}


// TESTS //

test( 'zlatbs.strided: main export is a function', function t() {
	assert.strictEqual( typeof zlatbs, 'function', 'main export is a function' );
});

test( 'zlatbs.strided: upper, no-transpose, non-unit (4x4 KD=2)', function t() {
	const tc = upper_notrans_nonunit_4x4;
	const n = 4;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 2.0, 1.0 );
	setZ( ABv, ldab, 2, 1, 3.0, -1.0 );
	setZ( ABv, ldab, 2, 2, 4.0, 2.0 );
	setZ( ABv, ldab, 2, 3, 5.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.5 );
	setZ( ABv, ldab, 1, 2, 2.0, -1.0 );
	setZ( ABv, ldab, 1, 3, 1.5, 1.0 );
	setZ( ABv, ldab, 0, 2, 0.5, 0.0 );
	setZ( ABv, ldab, 0, 3, 0.3, 0.2 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 1.0, -1.0, 3.0, 0.5, -0.5 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
	assertArrayClose( Array.from( CNORM ), tc.cnorm, TOL, 'cnorm' );
});

test( 'zlatbs.strided: lower, no-transpose, non-unit (4x4 KD=2)', function t() {
	const tc = lower_notrans_nonunit_4x4;
	const n = 4;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 3.0, 0.0 );
	setZ( ABv, ldab, 0, 1, 4.0, 1.0 );
	setZ( ABv, ldab, 0, 2, 2.0, -1.0 );
	setZ( ABv, ldab, 0, 3, 5.0, 2.0 );
	setZ( ABv, ldab, 1, 0, 1.0, 1.0 );
	setZ( ABv, ldab, 1, 1, 0.5, -0.5 );
	setZ( ABv, ldab, 1, 2, 2.0, 0.0 );
	setZ( ABv, ldab, 2, 0, 0.2, 0.1 );
	setZ( ABv, ldab, 2, 1, 0.3, -0.2 );
	const x = new Complex128Array([ 1.0, 0.0, 0.0, 1.0, 2.0, -1.0, -1.0, 0.5 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
	assertArrayClose( Array.from( CNORM ), tc.cnorm, TOL, 'cnorm' );
});

test( 'zlatbs.strided: upper, conjugate-transpose, non-unit (4x4 KD=2)', function t() {
	const tc = upper_conjtrans_nonunit_4x4;
	const n = 4;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 2.0, 1.0 );
	setZ( ABv, ldab, 2, 1, 3.0, -1.0 );
	setZ( ABv, ldab, 2, 2, 4.0, 2.0 );
	setZ( ABv, ldab, 2, 3, 5.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.5 );
	setZ( ABv, ldab, 1, 2, 2.0, -1.0 );
	setZ( ABv, ldab, 1, 3, 1.5, 1.0 );
	setZ( ABv, ldab, 0, 2, 0.5, 0.0 );
	setZ( ABv, ldab, 0, 3, 0.3, 0.2 );
	const x = new Complex128Array([ 1.0, 2.0, -1.0, 1.0, 0.5, -0.5, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'conjugate-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
	assertArrayClose( Array.from( CNORM ), tc.cnorm, TOL, 'cnorm' );
});

test( 'zlatbs.strided: upper, transpose, non-unit (4x4 KD=2)', function t() {
	const tc = upper_trans_nonunit_4x4;
	const n = 4;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 2.0, 1.0 );
	setZ( ABv, ldab, 2, 1, 3.0, -1.0 );
	setZ( ABv, ldab, 2, 2, 4.0, 2.0 );
	setZ( ABv, ldab, 2, 3, 5.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.5 );
	setZ( ABv, ldab, 1, 2, 2.0, -1.0 );
	setZ( ABv, ldab, 1, 3, 1.5, 1.0 );
	setZ( ABv, ldab, 0, 2, 0.5, 0.0 );
	setZ( ABv, ldab, 0, 3, 0.3, 0.2 );
	const x = new Complex128Array([ 1.0, 2.0, -1.0, 1.0, 0.5, -0.5, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
	assertArrayClose( Array.from( CNORM ), tc.cnorm, TOL, 'cnorm' );
});

test( 'zlatbs.strided: lower, no-transpose, unit (4x4 KD=2)', function t() {
	const tc = lower_notrans_unit_4x4;
	const n = 4;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 999.0, 999.0 );
	setZ( ABv, ldab, 0, 1, 999.0, 999.0 );
	setZ( ABv, ldab, 0, 2, 999.0, 999.0 );
	setZ( ABv, ldab, 0, 3, 999.0, 999.0 );
	setZ( ABv, ldab, 1, 0, 0.5, 0.5 );
	setZ( ABv, ldab, 1, 1, 1.0, -1.0 );
	setZ( ABv, ldab, 1, 2, -0.5, 0.25 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 1.0, -1.0, 2.0, 0.5, -0.5 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'no-transpose', 'unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
});

test( 'zlatbs.strided: lower, conjugate-transpose, non-unit (4x4 KD=2)', function t() {
	const tc = lower_conjtrans_nonunit_4x4;
	const n = 4;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 3.0, 0.0 );
	setZ( ABv, ldab, 0, 1, 4.0, 1.0 );
	setZ( ABv, ldab, 0, 2, 2.0, -1.0 );
	setZ( ABv, ldab, 0, 3, 5.0, 2.0 );
	setZ( ABv, ldab, 1, 0, 1.0, 1.0 );
	setZ( ABv, ldab, 1, 1, 0.5, -0.5 );
	setZ( ABv, ldab, 1, 2, 2.0, 0.0 );
	setZ( ABv, ldab, 2, 0, 0.2, 0.1 );
	setZ( ABv, ldab, 2, 1, 0.3, -0.2 );
	const x = new Complex128Array([ 1.0, -1.0, 2.0, 0.0, 0.0, 3.0, -1.0, 1.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'conjugate-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
});

test( 'zlatbs.strided: N=0 quick return', function t() {
	const tc = n0;
	const AB = new Complex128Array( 1 );
	const x = new Complex128Array( 1 );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', 0, 0, AB, 1, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zlatbs.strided: N=1 upper', function t() {
	const tc = n1_upper;
	const n = 1;
	const kd = 2;
	const AB = new Complex128Array( 3 );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 3.0, 4.0 );
	const x = new Complex128Array([ 5.0, -2.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.X, TOL, 'X' );
});

test( 'zlatbs.strided: singular upper (zero diagonal entry)', function t() {
	const tc = singular_upper;
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 2.0, 0.0 );
	setZ( ABv, ldab, 2, 1, 0.0, 0.0 );
	setZ( ABv, ldab, 2, 2, 3.0, 1.0 );
	setZ( ABv, ldab, 1, 1, 1.0, -1.0 );
	setZ( ABv, ldab, 1, 2, 0.5, 0.5 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 1.0, -1.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, tc.info );
	assertClose( scale[ 0 ], tc.scale, TOL, 'scale' );
});


// EDGE CASES: KD=0, N=2 //

test( 'zlatbs.strided: KD=0 upper no-transpose nonunit (purely diagonal)', function t() {
	const n = 3;
	const kd = 0;
	const AB = new Complex128Array( n );
	const ABv = reinterpret( AB, 0 );
	setZ( ABv, 1, 0, 0, 2.0, 0.0 );
	setZ( ABv, 1, 0, 1, 1.0, 1.0 );
	setZ( ABv, 1, 0, 2, 3.0, -1.0 );
	const x = new Complex128Array([ 4.0, 0.0, 2.0, 2.0, 9.0, 3.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: KD=0 lower transpose unit', function t() {
	const n = 2;
	const kd = 0;
	const AB = new Complex128Array( n );
	const ABv = reinterpret( AB, 0 );
	setZ( ABv, 1, 0, 0, 99.0, 99.0 );
	setZ( ABv, 1, 0, 1, 99.0, 99.0 );
	const x = new Complex128Array([ 1.0, 2.0, 3.0, 4.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'transpose', 'unit', 'no', n, kd, AB, 1, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.equal( scale[ 0 ], 1.0, 'scale=1 (no division)' );
});


// EDGE CASES: KD=N-1 (full band) //

test( 'zlatbs.strided: KD=N-1=2 upper full band 3x3', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 2.0, 0.5 );
	setZ( ABv, ldab, 1, 1, 0.5, 0.0 );
	setZ( ABv, ldab, 2, 1, 3.0, -1.0 );
	setZ( ABv, ldab, 0, 2, 0.25, 0.25 );
	setZ( ABv, ldab, 1, 2, 0.5, -0.5 );
	setZ( ABv, ldab, 2, 2, 4.0, 1.0 );
	const x = new Complex128Array([ 4.0, 1.0, 9.0, -2.0, 16.0, 3.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});


// CAREFUL OVERFLOW PATHS //

test( 'zlatbs.strided: careful path tiny diagonal upper N nonunit', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 0, 2, 0.5, 0.0 );
	setZ( ABv, ldab, 1, 2, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 2, 1e-300, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: careful path tiny diagonal upper transpose (non-conjugate)', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.5 );
	setZ( ABv, ldab, 2, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 0, 2, 0.5, 0.0 );
	setZ( ABv, ldab, 1, 2, 1.0, -0.5 );
	setZ( ABv, ldab, 2, 2, 1e-300, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: careful path tiny diagonal lower transpose (non-conjugate)', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 0, 1.0, 0.5 );
	setZ( ABv, ldab, 2, 0, 0.5, 0.0 );
	setZ( ABv, ldab, 0, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, -0.5 );
	setZ( ABv, ldab, 0, 2, 1e-300, 0.0 );
	const x = new Complex128Array([ 1.0, -1.0, 2.0, 0.5, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: zero diagonal in transpose careful path forces e_j', function t() {
	const n = 2;
	const kd = 1;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 1, 0, 1.0, 0.5 );
	setZ( ABv, ldab, 0, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 0.0, 0.0 );
	const x = new Complex128Array([ 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.equal( scale[ 0 ], 0.0, 'scale=0 for singular' );
});

test( 'zlatbs.strided: unit lower transpose careful path huge off-diagonal', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 99.0, 0.0 );
	setZ( ABv, ldab, 1, 0, 1e150, 0.0 );
	setZ( ABv, ldab, 2, 0, 1e150, 0.0 );
	setZ( ABv, ldab, 0, 1, 99.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1e150, 0.0 );
	setZ( ABv, ldab, 0, 2, 99.0, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'transpose', 'unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: careful path tiny diagonal upper conjugate-transpose', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 0, 2, 0.5, 0.0 );
	setZ( ABv, ldab, 1, 2, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 2, 1e-300, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'conjugate-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: careful path tiny diagonal lower N nonunit', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 0, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 0, 0.5, 0.0 );
	setZ( ABv, ldab, 0, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 0, 2, 1e-300, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: careful path tiny diagonal lower conjugate-transpose', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 0, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 0, 0.5, 0.0 );
	setZ( ABv, ldab, 0, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 0, 2, 1e-300, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'conjugate-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: huge CNORM triggers tscal scaling', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 2.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1e308, 0.0 );
	setZ( ABv, ldab, 2, 1, 3.0, 0.0 );
	setZ( ABv, ldab, 0, 2, 1e308, 0.0 );
	setZ( ABv, ldab, 1, 2, 1e308, 0.0 );
	setZ( ABv, ldab, 2, 2, 4.0, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: huge initial xmax pre-scaling', function t() {
	const n = 2;
	const kd = 1;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 1, 0, 1e-300, 0.0 );
	setZ( ABv, ldab, 0, 1, 1e-300, 0.0 );
	setZ( ABv, ldab, 1, 1, 1e-300, 0.0 );
	const x = new Complex128Array([ 1e308, 0.0, 1e308, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: unit upper careful path huge off-diagonal', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 99.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1e150, 0.0 );
	setZ( ABv, ldab, 2, 1, 99.0, 0.0 );
	setZ( ABv, ldab, 0, 2, 1e150, 0.0 );
	setZ( ABv, ldab, 1, 2, 1e150, 0.0 );
	setZ( ABv, ldab, 2, 2, 99.0, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: unit lower careful path huge off-diagonal', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 0, 0, 99.0, 0.0 );
	setZ( ABv, ldab, 1, 0, 1e150, 0.0 );
	setZ( ABv, ldab, 2, 0, 1e150, 0.0 );
	setZ( ABv, ldab, 0, 1, 99.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1e150, 0.0 );
	setZ( ABv, ldab, 0, 2, 99.0, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'lower', 'no-transpose', 'unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: unit upper transpose careful path', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 99.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 1e150, 0.0 );
	setZ( ABv, ldab, 2, 1, 99.0, 0.0 );
	setZ( ABv, ldab, 0, 2, 1e150, 0.0 );
	setZ( ABv, ldab, 1, 2, 1e150, 0.0 );
	setZ( ABv, ldab, 2, 2, 99.0, 0.0 );
	const x = new Complex128Array([ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'transpose', 'unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: zero diagonal in transpose path forces e_j', function t() {
	const n = 2;
	const kd = 1;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 1, 0, 1.0, 0.0 );
	setZ( ABv, ldab, 0, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 0.0, 0.0 );
	const x = new Complex128Array([ 2.0, 0.0, 3.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'conjugate-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.equal( scale[ 0 ], 0.0, 'scale=0 for singular' );
});

test( 'zlatbs.strided: huge x careful path forces per-step rec scaling', function t() {
	const n = 3;
	const kd = 2;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 2, 0, 1e-200, 0.0 );
	setZ( ABv, ldab, 1, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 1, 1e-200, 0.0 );
	setZ( ABv, ldab, 0, 2, 1.0, 0.0 );
	setZ( ABv, ldab, 1, 2, 1.0, 0.0 );
	setZ( ABv, ldab, 2, 2, 1e-200, 0.0 );
	const x = new Complex128Array([ 1e150, 0.0, 1e150, 0.0, 1e150, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( n );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});

test( 'zlatbs.strided: normin=yes path (precomputed CNORM)', function t() {
	const n = 3;
	const kd = 1;
	const AB = new Complex128Array( (kd + 1) * n );
	const ABv = reinterpret( AB, 0 );
	const ldab = kd + 1;
	setZ( ABv, ldab, 1, 0, 2.0, 0.0 );
	setZ( ABv, ldab, 0, 1, 1.0, 0.0 );
	setZ( ABv, ldab, 1, 1, 3.0, 0.0 );
	setZ( ABv, ldab, 0, 2, 1.0, 0.0 );
	setZ( ABv, ldab, 1, 2, 4.0, 0.0 );
	const x = new Complex128Array([ 4.0, 0.0, 9.0, 0.0, 16.0, 0.0 ]);
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array([ 0.0, 1.0, 1.0 ]);
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'yes', n, kd, AB, 1, ldab, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.equal( info, 0 );
	assert.ok( allFinite( reinterpret( x, 0 ) ), 'x finite' );
});


// VALIDATION ERRORS //

test( 'zlatbs.strided: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zlatbs( 'invalid', 'no-transpose', 'non-unit', 'no', 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatbs.strided: throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zlatbs( 'upper', 'bad', 'non-unit', 'no', 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatbs.strided: throws TypeError for invalid diag', function t() {
	assert.throws( function throws() {
		zlatbs( 'upper', 'no-transpose', 'bad', 'no', 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatbs.strided: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', -1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});


// Regression: the growth-bound loop for the non-transposed, non-unit solve
// left early (Fortran `GO TO`) but then still applied `grow = xbnd`, so a
// solution that would overflow was routed to the unscaled fast path and
// returned NaN with scale = 1 (see test/harness/LEARNINGS.md, 2026-11-18).
function stressEntry( i, j ) {
	if ( i === j ) {
		return 2.0;
	}
	return 1.0e40 * ( ( ( i + ( 2 * j ) ) % 5 ) - 1.5 );
}

function stressSolve( uplo, trans, diag ) {
	const N = 12;
	const kd = N - 1;
	let i, j, k;
	const AB = new Complex128Array( N * N );
	const ABv = reinterpret( AB, 0 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( ( uplo === 'upper' ) ? i <= j : i >= j ) {
				k = ( ( uplo === 'upper' ) ? kd + i - j : i - j ) + ( j * N );
				ABv[ 2 * k ] = stressEntry( i, j );
				ABv[ ( 2 * k ) + 1 ] = 0.5 * stressEntry( j, i );
			}
		}
	}
	const x = new Complex128Array( N );
	const xv = reinterpret( x, 0 );
	for ( i = 0; i < N; i++ ) {
		xv[ 2 * i ] = 1.0;
	}
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( N );
	zlatbs( uplo, trans, diag, 'no', N, kd, AB, 1, N, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.ok( scale[ 0 ] > 0.0 && scale[ 0 ] < 1.0, uplo + ' ' + trans + ' ' + diag + ': solution was rescaled (scale = ' + scale[ 0 ] + ')' );
	for ( i = 0; i < 2 * N; i++ ) {
		assert.ok( Number.isFinite( xv[ i ] ), uplo + ' ' + trans + ' ' + diag + ': x[' + i + '] is finite (got ' + xv[ i ] + ')' );
	}
}

test( 'zlatbs: no-transpose non-unit solve rescales instead of overflowing (upper)', function t() {
	stressSolve( 'upper', 'no-transpose', 'non-unit' );
});

test( 'zlatbs: no-transpose non-unit solve rescales instead of overflowing (lower)', function t() {
	stressSolve( 'lower', 'no-transpose', 'non-unit' );
});

test( 'zlatbs: every trans x diag x uplo solve rescales instead of overflowing (careful path)', function t() {
	const TRANS = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
	const UPLO = [ 'upper', 'lower' ];
	const DIAG = [ 'non-unit', 'unit' ];
	TRANS.forEach( function eachTrans( trans ) {
		UPLO.forEach( function eachUplo( uplo ) {
			DIAG.forEach( function eachDiag( diag ) {
				stressSolve( uplo, trans, diag );
			});
		});
	});
});

test( 'zlatbs: careful-path scale uses BIGNUM built from DLAMCH(\'Precision\') (ticket 0089)', function t() {
	// Reference (zlatbs.f), N = 1, A = [1], b = [6e299 + 8e299i], upper, no-transpose, non-unit, normin = 'no':
	// SMLNUM = DLAMCH('Safe minimum')/DLAMCH('Precision') = 2^-1022/2^-52 = 2^-970, BIGNUM = 2^970.
	// CNORM(1) = 0, so TSCAL = 1. XMAX = CABS2(b) = 3e299 + 4e299 = 7e299. GROW = HALF/XMAX ~ 7e-301 <= SMLNUM (~1e-292), so the careful path runs.
	// XMAX > BIGNUM*HALF = 2^969, so SCALE = (BIGNUM*HALF)/XMAX = 2^969/7e299 ~ 7.13e-9; the division by A(1,1) = 1 needs no further rescaling.
	// With DLAMCH('Epsilon') = 2^-53, BIGNUM would be 2^969 and SCALE half as large.
	const A = new Complex128Array( [ 1.0, 0.0 ] );
	const x = new Complex128Array( [ 6e299, 8e299 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const expected = Math.pow( 2.0, 969 ) / ( ( 6e299 / 2.0 ) + ( 8e299 / 2.0 ) );
	const info = zlatbs( 'upper', 'no-transpose', 'non-unit', 'no', 1, 0, A, 1, 1, 0, x, 1, 0, scale, CNORM, 1, 0 ); // eslint-disable-line max-len
	const xv = reinterpret( x, 0 );
	assert.equal( info, 0 );
	assert.ok( Math.abs( scale[ 0 ] - expected ) <= 1e-15 * expected, 'scale: expected ' + expected + ', got ' + scale[ 0 ] ); // eslint-disable-line max-len
	assert.ok( Math.abs( xv[ 0 ] - ( 6e299 * expected ) ) <= 1e-15 * 6e299 * expected, 'x re: ' + xv[ 0 ] ); // eslint-disable-line max-len
	assert.ok( Math.abs( xv[ 1 ] - ( 8e299 * expected ) ) <= 1e-15 * 8e299 * expected, 'x im: ' + xv[ 1 ] ); // eslint-disable-line max-len
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every UPLO x TRANS x DIAG x NORMIN, inputs
// from ten families (well conditioned, diagonal below SMLNUM, small diagonal
// with a huge right-hand side, column norms above BIGNUM with and without a
// huge diagonal, one zero diagonal at each end and in the middle, log-uniform
// magnitudes, large off-diagonals, off-diagonals near BIGNUM / KD, log-uniform
// over half the range), each entry with a random phase, and the reference
// outputs x, scale and CNORM (`test/fortran/test_zlatbs.f90`), which the JS
// matches bit for bit (the same operations in the same order; complex arrays
// are interleaved re, im). Each case runs twice: unit strides with unused band
// slots NaN and a sentinel tail past x and CNORM, and a padded, strided,
// offset layout that must agree with the first bit for bit. Its sentinel is
// near BIGNUM, so a read past the end of x (an `izamax` count one long)
// changes the scaling and the result.

/**
* Returns whether band slot `r` of column `j` stores a matrix entry.
*
* @private
* @param {Object} tc - test case
* @param {NonNegativeInteger} r - band row
* @param {NonNegativeInteger} j - column
* @returns {boolean} boolean
*/
function inBand( tc, r, j ) {
	if ( tc.uplo === 'U' ) {
		return r >= tc.kd - j;
	}
	return r < tc.N - j;
}

/**
* Solves one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`pad`, `sx`, `ox`, `sc`, `oc`, `lda`, `oa`, `fill`), in complex elements
* @returns {Object} results
*/
function solveBattery( tc, lay ) {
	const ldab = tc.kd + 1;
	const N = tc.N;
	const AB = new Complex128Array( lay.oa + ( lay.lda * N ) );
	const x = new Complex128Array( lay.ox + ( lay.sx * N ) + lay.pad );
	const CNORM = new Float64Array( lay.oc + ( lay.sc * N ) + lay.pad );
	const scale = new Float64Array([ -1.0 ]);
	const av = reinterpret( AB, 0 );
	const xv = reinterpret( x, 0 );
	let info;
	let k;
	let r;
	let j;
	av.fill( NaN );
	xv.fill( lay.fill );
	CNORM.fill( lay.fill );
	for ( j = 0; j < N; j++ ) {
		for ( r = 0; r < ldab; r++ ) {
			if ( inBand( tc, r, j ) ) {
				k = 2 * ( lay.oa + r + ( j * lay.lda ) );
				av[ k ] = tc.AB[ 2 * ( r + ( j * ldab ) ) ];
				av[ k + 1 ] = tc.AB[ ( 2 * ( r + ( j * ldab ) ) ) + 1 ];
			}
		}
		k = 2 * ( lay.ox + ( j * lay.sx ) );
		xv[ k ] = tc.x0[ 2 * j ];
		xv[ k + 1 ] = tc.x0[ ( 2 * j ) + 1 ];
		CNORM[ lay.oc + ( j * lay.sc ) ] = tc.cnorm0[ j ];
	}
	info = zlatbs( ( tc.uplo === 'U' ) ? 'upper' : 'lower', TRANS_NAMES[ tc.trans ], ( tc.diag === 'N' ) ? 'non-unit' : 'unit', ( tc.normin === 'N' ) ? 'no' : 'yes', N, tc.kd, AB, 1, lay.lda, lay.oa, x, lay.sx, lay.ox, scale, CNORM, lay.sc, lay.oc );
	return {
		'info': info,
		'scale': scale[ 0 ],
		'x': xv,
		'CNORM': CNORM
	};
}

/**
* Returns the entries of a strided vector, and asserts that every other slot still holds the sentinel.
*
* @private
* @param {Float64Array} v - buffer
* @param {NonNegativeInteger} N - length
* @param {PositiveInteger} s - stride
* @param {NonNegativeInteger} o - offset
* @param {PositiveInteger} w - entry width (2 for interleaved complex)
* @param {number} fill - sentinel
* @param {string} msg - message
* @returns {Array} entries
*/
function gather( v, N, s, o, w, fill, msg ) {
	const out = [];
	let e;
	let i;
	for ( i = 0; i < v.length; i++ ) {
		e = Math.floor( i / w );
		if ( e >= o && ( e - o ) % s === 0 && ( e - o ) / s < N ) {
			out.push( v[ i ] );
		} else {
			assert.ok( v[ i ] === fill, msg + ': slot ' + i + ' outside the vector was written (' + v[ i ] + ')' );
		}
	}
	return out;
}

test( 'zlatbs.strided: reference battery (x, scale, CNORM; sentinels; layout invariance)', function t() {
	const unit = {
		'pad': 3,
		'sx': 1,
		'ox': 0,
		'sc': 1,
		'oc': 0,
		'lda': 0,
		'oa': 0,
		'fill': 4096.0
	};
	let other;
	let base;
	let tc;
	let xs;
	let cs;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.lda = tc.kd + 1;
		base = solveBattery( tc, unit );
		assert.equal( base.info, 0, tc.name + ': info' );
		assert.ok( Object.is( base.scale, tc.scale ), tc.name + ': scale expected ' + tc.scale + ', got ' + base.scale );
		xs = gather( base.x, tc.N, 1, 0, 2, 4096.0, tc.name + ': x' );
		cs = gather( base.CNORM, tc.N, 1, 0, 1, 4096.0, tc.name + ': CNORM' );
		assert.deepStrictEqual( xs, tc.x, tc.name + ': x' );
		assert.deepStrictEqual( cs, tc.cnorm, tc.name + ': CNORM' );
		other = solveBattery( tc, {
			'pad': 2,
			'sx': 2,
			'ox': 3,
			'sc': 3,
			'oc': 1,
			'lda': tc.kd + 3,
			'oa': 2,
			'fill': BIG_SENTINEL
		});
		assert.ok( Object.is( other.scale, base.scale ), tc.name + ': strided scale' );
		assert.deepStrictEqual( gather( other.x, tc.N, 2, 3, 2, BIG_SENTINEL, tc.name + ': strided x' ), xs, tc.name + ': strided x' );
		assert.deepStrictEqual( gather( other.CNORM, tc.N, 3, 1, 1, BIG_SENTINEL, tc.name + ': strided CNORM' ), cs, tc.name + ': strided CNORM' );
	}
});

/**
* Returns the interleaved column-major N-by-N complex triangle: well scaled, or with a tiny diagonal and large off-diagonal entries, so that the solve must rescale.
*/
function negStrideTriangle( uplo, N, tiny ) {
	const A = new Float64Array( 2 * N * N );
	let s = 7;
	let i, j, k, v, w;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			s = ( s * 48271 ) % 2147483647;
			v = ( ( s / 2147483647 ) * 2.0 ) - 1.0;
			s = ( s * 48271 ) % 2147483647;
			w = ( ( s / 2147483647 ) * 2.0 ) - 1.0;
			k = 2 * ( i + ( j * N ) );
			if ( i === j ) {
				A[ k ] = ( tiny ) ? 1e-150 * ( 1 + i ) : 2.0 + v;
				A[ k + 1 ] = ( tiny ) ? 0.0 : w;
			} else if ( ( uplo === 'upper' ) ? ( i < j ) : ( i > j ) ) {
				A[ k ] = ( tiny ) ? v * 1e10 : v;
				A[ k + 1 ] = ( tiny ) ? w * 1e10 : w;
			}
		}
	}
	return A;
}

/**
* Stores the rows of a column-major interleaved complex matrix (R rows, C columns) in reverse order, for a negative row stride.
*/
function reverseRows( A, R, C ) {
	const out = new Float64Array( A.length );
	let i, j;
	for ( j = 0; j < C; j++ ) {
		for ( i = 0; i < R; i++ ) {
			out[ 2 * ( ( R - 1 - i ) + ( j * R ) ) ] = A[ 2 * ( i + ( j * R ) ) ];
			out[ ( 2 * ( ( R - 1 - i ) + ( j * R ) ) ) + 1 ] = A[ ( 2 * ( i + ( j * R ) ) ) + 1 ];
		}
	}
	return out;
}

test( 'zlatbs: a negative row stride gives the same x, scale and CNORM as a positive one (ticket 0044)', function t() {
	const N = 4;
	[ 'upper', 'lower' ].forEach( function eachUplo( uplo ) {
		[ 'no-transpose', 'transpose', 'conjugate-transpose' ].forEach( function eachTrans( trans ) {
			[ false, true ].forEach( function eachScaling( tiny ) {
				check( uplo, trans, tiny );
			});
		});
	});

	function check( uplo, trans, tiny ) {
		const A = negStrideTriangle( uplo, N, tiny );
		const kd = N - 1;
		const AB = new Float64Array( 2 * ( kd + 1 ) * N );
		let i, j, r;
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				if ( ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j ) ) {
					r = ( ( uplo === 'upper' ) ? kd + i - j : i - j ) + ( j * ( kd + 1 ) );
					AB[ 2 * r ] = A[ 2 * ( i + ( j * N ) ) ];
					AB[ ( 2 * r ) + 1 ] = A[ ( 2 * ( i + ( j * N ) ) ) + 1 ];
				}
			}
		}
		const pos = run( AB, 1, 0 );
		const neg = run( reverseRows( AB, kd + 1, N ), -1, kd );
		assert.deepStrictEqual( neg, pos, uplo + ' ' + trans + ( ( tiny ) ? ' rescaled' : '' ) );

		function run( Am, s1, o ) {
			const x = new Complex128Array( [ 1, 0.5, -2, 0, 3, -1, -4, 2 ] );
			const scale = new Float64Array( 1 );
			const CNORM = new Float64Array( N );
			zlatbs( uplo, trans, 'non-unit', 'no', N, kd, new Complex128Array( Am ), s1, kd + 1, o, x, 1, 0, scale, CNORM, 1, 0 );
			return [ Array.from( reinterpret( x, 0 ) ), scale[ 0 ], Array.from( CNORM ) ];
		}
	}
});

test( 'zlatbs: signed zeros at the mixed real/complex products (reference bits)', function t() {
	// gfortran forms AB(maind,j)*TSCAL and -X(j)*TSCAL as complex products with ( TSCAL, +0 ) (ticket 0152). Off-diagonals near 1e150 force the careful solve; the diagonal's imaginary part is +0 (_p) or -0 (_m).
	const UPLOS = [ [ 'U', 'upper' ], [ 'L', 'lower' ] ];
	const TRANS = [ [ 'N', 'no-transpose' ], [ 'T', 'transpose' ], [ 'C', 'conjugate-transpose' ] ];
	const DIAGS = [ [ 'N', 'non-unit' ], [ 'U', 'unit' ] ];
	const SIGNS = [ [ 'p', 0.0 ], [ 'm', -0.0 ] ];
	let scale;
	let CNORM;
	let uplo;
	let trans;
	let diag;
	let key;
	let di;
	let A;
	let x;
	for ( const sg of SIGNS ) {
		di = sg[ 1 ];
		for ( const u of UPLOS ) {
			uplo = u[ 1 ];
			for ( const tr of TRANS ) {
				trans = tr[ 1 ];
				for ( const d of DIAGS ) {
					diag = d[ 1 ];
					key = 'x_' + u[ 0 ] + tr[ 0 ] + d[ 0 ] + '_' + sg[ 0 ];
					A = new Complex128Array( ( uplo === 'upper' ) ? [ 0.0, 0.0, 0.0, 0.0, 2.0, di, 0.0, 0.0, 1e150, 0.0, 2.0, di, 1e150, 0.0, -1e150, 0.0, 2.0, di ] : [ 2.0, di, 1e150, 0.0, 1e150, 0.0, 2.0, di, -1e150, 0.0, 0.0, 0.0, 2.0, di, 0.0, 0.0, 0.0, 0.0 ] );
					x = new Complex128Array( [ 1.0, -0.0, 2.0, -0.0, 3.0, -0.0 ] );
					scale = new Float64Array( 1 );
					CNORM = new Float64Array( 3 );
					zlatbs( uplo, trans, diag, 'no', 3, 2, A, 1, 3, 0, x, 1, 0, scale, CNORM, 1, 0 );
					assertReference( reinterpret( x, 0 ), signed_zeros[ key ], key );
				}
			}
		}
	}
});
