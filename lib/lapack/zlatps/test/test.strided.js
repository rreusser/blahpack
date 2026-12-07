/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlatps from './../lib/strided.js';

import fxUpperN from './fixtures/upper_n_nonunit.json' with { type: 'json' };
import fxLowerN from './fixtures/lower_n_nonunit.json' with { type: 'json' };
import fxUpperC from './fixtures/upper_c_nonunit.json' with { type: 'json' };
import fxLowerC from './fixtures/lower_c_nonunit.json' with { type: 'json' };
import fxUpperNUnit from './fixtures/upper_n_unit.json' with { type: 'json' };
import fxLowerNUnit from './fixtures/lower_n_unit.json' with { type: 'json' };
import fxUpperCUnit from './fixtures/upper_c_unit.json' with { type: 'json' };
import fxLowerCUnit from './fixtures/lower_c_unit.json' with { type: 'json' };
import fxNZero from './fixtures/n_zero.json' with { type: 'json' };
import fxNOne from './fixtures/n_one.json' with { type: 'json' };
import fxUpperNNorminY from './fixtures/upper_n_normin_y.json' with { type: 'json' };
import fxUpperN4x4 from './fixtures/upper_n_4x4.json' with { type: 'json' };
import fxLowerC4x4 from './fixtures/lower_c_4x4.json' with { type: 'json' };
import fxLowerTUnitNorminY from './fixtures/lower_t_unit_norminy.json' with { type: 'json' };
import fxUpperNCareful from './fixtures/upper_n_careful.json' with { type: 'json' };
import fxLowerNCareful from './fixtures/lower_n_careful.json' with { type: 'json' };
import fxUpperCCareful from './fixtures/upper_c_careful.json' with { type: 'json' };
import fxLowerCCareful from './fixtures/lower_c_careful.json' with { type: 'json' };
import fxUpperNUnitCareful from './fixtures/upper_n_unit_careful.json' with { type: 'json' };
import battery from './fixtures/battery.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };


// VARIABLES //

const TOL = 1e-10;
const BIG_SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM
const TRANS = {
	'N': 'no-transpose',
	'T': 'transpose',
	'C': 'conjugate-transpose'
};


// FUNCTIONS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

function arraysClose( got, expected, tol ) {
	let i;
	if ( got.length !== expected.length ) {
		return false;
	}
	for ( i = 0; i < expected.length; i++ ) {
		if ( !close( got[ i ], expected[ i ], tol ) ) {
			return false;
		}
	}
	return true;
}

function makeAP( interleaved ) {
	const arr = new Complex128Array( interleaved.length / 2 );
	const v = reinterpret( arr, 0 );
	let i;
	for ( i = 0; i < interleaved.length; i++ ) {
		v[ i ] = interleaved[ i ];
	}
	return arr;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zlatps, 'function' );
});

test( 'zlatps.strided: upper, no-transpose, non-unit (3x3)', function t() {
	const AP = makeAP( [ 2.0, 1.0, 1.0, 1.0, 3.0, 0.5, 0.5, 0.0, 1.0, -1.0, 4.0, -1.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperN.info );
	assert.ok( close( scale[ 0 ], fxUpperN.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxUpperN.x, TOL ), 'x matches' );
	assert.ok( arraysClose( CNORM, fxUpperN.cnorm, TOL ), 'cnorm matches' );
});

test( 'zlatps.strided: lower, no-transpose, non-unit (3x3)', function t() {
	const AP = makeAP( [ 2.0, 1.0, 1.0, 1.0, 0.5, 0.0, 3.0, 0.5, 1.0, -1.0, 4.0, -1.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerN.info );
	assert.ok( close( scale[ 0 ], fxLowerN.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxLowerN.x, TOL ) );
	assert.ok( arraysClose( CNORM, fxLowerN.cnorm, TOL ) );
});

test( 'zlatps.strided: upper, conjugate-transpose, non-unit (3x3)', function t() {
	const AP = makeAP( [ 2.0, 1.0, 1.0, 1.0, 3.0, 0.5, 0.5, 0.0, 1.0, -1.0, 4.0, -1.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperC.info );
	assert.ok( close( scale[ 0 ], fxUpperC.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxUpperC.x, TOL ) );
});

test( 'zlatps.strided: lower, conjugate-transpose, non-unit (3x3)', function t() {
	const AP = makeAP( [ 2.0, 1.0, 1.0, 1.0, 0.5, 0.0, 3.0, 0.5, 1.0, -1.0, 4.0, -1.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'conjugate-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerC.info );
	assert.ok( close( scale[ 0 ], fxLowerC.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxLowerC.x, TOL ) );
});

test( 'zlatps.strided: upper, no-transpose, unit diagonal (3x3)', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0, 1.0, 99.0, 99.0, 0.5, 0.0, 1.0, -1.0, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNUnit.info );
	assert.ok( close( scale[ 0 ], fxUpperNUnit.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxUpperNUnit.x, TOL ) );
});

test( 'zlatps.strided: lower, no-transpose, unit diagonal (3x3)', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0, 1.0, 0.5, 0.0, 99.0, 99.0, 1.0, -1.0, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerNUnit.info );
	assert.ok( close( scale[ 0 ], fxLowerNUnit.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxLowerNUnit.x, TOL ) );
});

test( 'zlatps.strided: upper, conjugate-transpose, unit diagonal', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0, 1.0, 99.0, 99.0, 0.5, 0.0, 1.0, -1.0, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'conjugate-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperCUnit.info );
	assert.ok( close( scale[ 0 ], fxUpperCUnit.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxUpperCUnit.x, TOL ) );
});

test( 'zlatps.strided: lower, conjugate-transpose, unit diagonal', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0, 1.0, 0.5, 0.0, 99.0, 99.0, 1.0, -1.0, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'conjugate-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerCUnit.info );
	assert.ok( close( scale[ 0 ], fxLowerCUnit.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxLowerCUnit.x, TOL ) );
});

test( 'zlatps.strided: N=0 quick return', function t() {
	const AP = new Complex128Array( 1 );
	const x = new Complex128Array( 1 );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 0, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxNZero.info );
});

test( 'zlatps.strided: N=1', function t() {
	const AP = makeAP( [ 5.0, 2.0 ] );
	const x = makeAP( [ 10.0, -3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 1, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxNOne.info );
	assert.ok( close( scale[ 0 ], fxNOne.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxNOne.x, TOL ) );
});

test( 'zlatps.strided: upper, no-transpose, non-unit, normin=yes (3x3)', function t() {
	const AP = makeAP( [ 2.0, 1.0, 1.0, 1.0, 3.0, 0.5, 0.5, 0.0, 1.0, -1.0, 4.0, -1.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( [ 0.0, 2.0, 2.5 ] );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'yes', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNNorminY.info );
	assert.ok( close( scale[ 0 ], fxUpperNNorminY.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxUpperNNorminY.x, TOL ) );
});

test( 'zlatps.strided: lower, transpose, unit, normin=yes (3x3)', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0, 1.0, 0.5, 0.0, 99.0, 99.0, 1.0, -1.0, 99.0, 99.0 ] );
	const x = makeAP( [ 5.0, 1.0, 3.0, -2.0, 1.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( [ 2.5, 2.0, 0.0 ] );
	const info = zlatps( 'lower', 'transpose', 'unit', 'yes', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerTUnitNorminY.info );
	assert.ok( close( scale[ 0 ], fxLowerTUnitNorminY.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxLowerTUnitNorminY.x, TOL ) );
});

test( 'zlatps.strided: 4x4 upper, no-transpose', function t() {
	const AP = makeAP( [ 3.0, 0.0, 1.0, 0.5, 4.0, 1.0, 0.0, 1.0, 1.0, 0.0, 2.0, -1.0, 0.5, 0.0, 0.0, 0.5, 1.0, 1.0, 5.0, 0.0 ] );
	const x = makeAP( [ 1.0, 1.0, 2.0, 0.0, 0.0, 3.0, 1.0, -2.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 4 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 4, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperN4x4.info );
	assert.ok( close( scale[ 0 ], fxUpperN4x4.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxUpperN4x4.x, TOL ) );
});

test( 'zlatps.strided: 4x4 lower, conjugate-transpose', function t() {
	const AP = makeAP( [ 3.0, 0.0, 1.0, 0.5, 0.0, 1.0, 0.5, 0.0, 4.0, 1.0, 1.0, 0.0, 0.0, 0.5, 2.0, -1.0, 1.0, 1.0, 5.0, 0.0 ] );
	const x = makeAP( [ 1.0, 1.0, 2.0, 0.0, 0.0, 3.0, 1.0, -2.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 4 );
	const info = zlatps( 'lower', 'conjugate-transpose', 'non-unit', 'no', 4, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerC4x4.info );
	assert.ok( close( scale[ 0 ], fxLowerC4x4.scale, TOL ) );
	assert.ok( arraysClose( reinterpret( x, 0 ), fxLowerC4x4.x, TOL ) );
});

test( 'zlatps.strided: upper N careful (tiny diagonal)', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0, 1.0, 1.0e-300, 0.0, 0.5, 0.0, 1.0, -1.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNCareful.info );
	assert.ok( close( scale[ 0 ], fxUpperNCareful.scale, TOL ) );
});

test( 'zlatps.strided: lower N careful (tiny diagonal)', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0, 1.0, 0.5, 0.0, 1.0e-300, 0.0, 1.0, -1.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerNCareful.info );
	assert.ok( close( scale[ 0 ], fxLowerNCareful.scale, TOL ) );
});

test( 'zlatps.strided: upper C careful (tiny diagonal)', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0, 1.0, 1.0e-300, 0.0, 0.5, 0.0, 1.0, -1.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperCCareful.info );
	assert.ok( close( scale[ 0 ], fxUpperCCareful.scale, TOL ) );
});

test( 'zlatps.strided: lower C careful (tiny diagonal)', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0, 1.0, 0.5, 0.0, 1.0e-300, 0.0, 1.0, -1.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'conjugate-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerCCareful.info );
	assert.ok( close( scale[ 0 ], fxLowerCCareful.scale, TOL ) );
});

test( 'zlatps.strided: upper N unit careful (huge off-diagonal)', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0e150, 1.0e150, 99.0, 99.0, 1.0e150, 0.0, 1.0e150, -1.0e150, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNUnitCareful.info );
	assert.ok( close( scale[ 0 ], fxUpperNUnitCareful.scale, TOL ) );
});

test( 'zlatps.strided: upper transpose (non-conjugate) non-unit', function t() {
	const AP = makeAP( [ 2.0, 1.0, 1.0, 1.0, 3.0, 0.5, 0.5, 0.0, 1.0, -1.0, 4.0, -1.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 1.0 );
	// finiteness check
	const v = reinterpret( x, 0 );
	for ( let i = 0; i < v.length; i++ ) {
		assert.ok( isFinite( v[ i ] ) );
	}
});

test( 'zlatps.strided: lower transpose unit', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0, 1.0, 0.5, 0.0, 99.0, 99.0, 1.0, -1.0, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 1.0 );
});

test( 'zlatps.strided: upper transpose careful (tiny diagonal)', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0, 1.0, 1.0e-300, 0.0, 0.5, 0.0, 1.0, -1.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	const v = reinterpret( x, 0 );
	for ( let i = 0; i < v.length; i++ ) {
		assert.ok( isFinite( v[ i ] ) );
	}
});

test( 'zlatps.strided: lower transpose careful (tiny diagonal)', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0, 1.0, 0.5, 0.0, 1.0e-300, 0.0, 1.0, -1.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'lower', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatps.strided: upper transpose unit careful', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0e150, 1.0e150, 99.0, 99.0, 1.0e150, 0.0, 1.0e150, -1.0e150, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatps.strided: upper conjugate-transpose unit careful (huge off-diagonal)', function t() {
	const AP = makeAP( [ 99.0, 99.0, 1.0e150, 1.0e150, 99.0, 99.0, 1.0e150, 0.0, 1.0e150, -1.0e150, 99.0, 99.0 ] );
	const x = makeAP( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'conjugate-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatps.strided: huge x triggers transpose rec scaling', function t() {
	// huge x + huge CNORM forces rec-scaling block in transpose careful path.
	const AP = makeAP( [ 1.0e-200, 0.0, 1.0e200, 1.0e200, 1.0e-200, 0.0, 1.0e200, 0.0, 1.0e200, 0.0, 1.0e-200, 0.0 ] );
	const x = makeAP( [ 1.0e150, 1.0e150, 1.0e150, 1.0e150, 1.0e150, 1.0e150 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatps.strided: huge x triggers conjugate-transpose rec scaling', function t() {
	const AP = makeAP( [ 1.0e-200, 0.0, 1.0e200, 1.0e200, 1.0e-200, 0.0, 1.0e200, 0.0, 1.0e200, 0.0, 1.0e-200, 0.0 ] );
	const x = makeAP( [ 1.0e150, 1.0e150, 1.0e150, 1.0e150, 1.0e150, 1.0e150 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = zlatps( 'upper', 'conjugate-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatps.strided: zero diagonal forces unit-vector substitution', function t() {
	const AP = makeAP( [ 0.0, 0.0, 1.0, 1.0, 1.0, 0.0 ] );
	const x = makeAP( [ 2.0, 0.0, 3.0, 1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0 );
});

test( 'zlatps.strided: zero diagonal in transpose path', function t() {
	const AP = makeAP( [ 1.0, 0.0, 1.0, 0.0, 0.0, 0.0 ] );
	const x = makeAP( [ 2.0, 0.0, 3.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = zlatps( 'upper', 'transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0 );
});

test( 'zlatps.strided: zero diagonal in conjugate-transpose path', function t() {
	const AP = makeAP( [ 1.0, 0.0, 1.0, 0.0, 0.0, 0.0 ] );
	const x = makeAP( [ 2.0, 0.0, 3.0, 0.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = zlatps( 'upper', 'conjugate-transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 0.0 );
});

test( 'zlatps.strided: huge initial xmax triggers pre-scale', function t() {
	const AP = makeAP( [ 1.0e-300, 0.0, 1.0e-300, 0.0, 1.0e-300, 0.0 ] );
	const x = makeAP( [ 1.0e308, 0.0, 1.0e308, 0.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = zlatps( 'upper', 'no-transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zlatps.strided: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zlatps( 'invalid', 'no-transpose', 'non-unit', 'no', 1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatps.strided: throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		zlatps( 'upper', 'bad', 'non-unit', 'no', 1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatps.strided: throws TypeError for invalid diag', function t() {
	assert.throws( function throws() {
		zlatps( 'upper', 'no-transpose', 'bad', 'no', 1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zlatps.strided: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlatps( 'upper', 'no-transpose', 'non-unit', 'no', -1, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every UPLO x TRANS x DIAG x NORMIN, complex
// inputs from ten families (well conditioned, diagonal below SMLNUM, small
// diagonal with a huge right-hand side, column norms above BIGNUM with and
// without a huge diagonal, one zero diagonal, log-uniform magnitudes, large
// off-diagonals, off-diagonals near BIGNUM / N, log-uniform over half the
// range), each with its special column first, middle or last, plus cases found
// by mutating base.js, and the reference outputs x, scale and CNORM
// (`test/fortran/test_zlatps.f90`), which the JS matches bit for bit. Each case
// runs twice: unit strides with the (unreferenced) unit diagonal NaN and a
// sentinel tail past x and CNORM, and a padded, strided, offset layout with
// NaN between the AP entries, which must agree with the first bit for bit. Its
// sentinel is near BIGNUM, so a read past the end of x changes the scaling.

/**
* Returns the packed index (0-based) of the diagonal of column `j`.
*
* @private
* @param {Object} tc - test case
* @param {NonNegativeInteger} j - column
* @returns {NonNegativeInteger} packed index
*/
function diagIndex( tc, j ) {
	if ( tc.uplo === 'U' ) {
		return ( ( j * ( j + 1 ) ) / 2 ) + j;
	}
	return ( j * tc.N ) - ( ( j * ( j - 1 ) ) / 2 );
}

/**
* Solves one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`pad`, `sa`, `oa`, `sx`, `ox`, `sc`, `oc`, `fill`)
* @returns {Object} results
*/
function solveBattery( tc, lay ) {
	const np = ( tc.N * ( tc.N + 1 ) ) / 2;
	const N = tc.N;
	const AP = new Complex128Array( lay.oa + ( lay.sa * np ) + lay.pad );
	const x = new Complex128Array( lay.ox + ( lay.sx * N ) + lay.pad );
	const CNORM = new Float64Array( lay.oc + ( lay.sc * N ) + lay.pad );
	const scale = new Float64Array([ -1.0 ]);
	const av = reinterpret( AP, 0 );
	const xv = reinterpret( x, 0 );
	let info;
	let k;
	let j;
	av.fill( NaN );
	xv.fill( lay.fill );
	CNORM.fill( lay.fill );
	for ( k = 0; k < np; k++ ) {
		av[ 2 * ( lay.oa + ( k * lay.sa ) ) ] = tc.AP[ 2 * k ];
		av[ ( 2 * ( lay.oa + ( k * lay.sa ) ) ) + 1 ] = tc.AP[ ( 2 * k ) + 1 ];
	}
	for ( j = 0; j < N; j++ ) {
		if ( tc.diag === 'U' ) {
			k = lay.oa + ( diagIndex( tc, j ) * lay.sa );
			av[ 2 * k ] = NaN;
			av[ ( 2 * k ) + 1 ] = NaN;
		}
		xv[ 2 * ( lay.ox + ( j * lay.sx ) ) ] = tc.x0[ 2 * j ];
		xv[ ( 2 * ( lay.ox + ( j * lay.sx ) ) ) + 1 ] = tc.x0[ ( 2 * j ) + 1 ];
		CNORM[ lay.oc + ( j * lay.sc ) ] = tc.cnorm0[ j ];
	}
	const before = Array.from( av );
	info = zlatps( ( tc.uplo === 'U' ) ? 'upper' : 'lower', TRANS[ tc.trans ], ( tc.diag === 'N' ) ? 'non-unit' : 'unit', ( tc.normin === 'N' ) ? 'no' : 'yes', N, AP, lay.sa, lay.oa, x, lay.sx, lay.ox, scale, CNORM, lay.sc, lay.oc );
	for ( k = 0; k < av.length; k++ ) {
		assert.ok( Object.is( av[ k ], before[ k ] ), tc.name + ': AP slot ' + k + ' was written' );
	}
	return {
		'info': info,
		'scale': scale[ 0 ],
		'x': xv,
		'CNORM': CNORM
	};
}

/**
* Returns the entries of a strided vector of `w`-wide elements, and asserts that every other slot still holds the sentinel.
*
* @private
* @param {Float64Array} v - buffer
* @param {PositiveInteger} w - element width (1 real, 2 complex)
* @param {NonNegativeInteger} N - length
* @param {PositiveInteger} s - stride (elements)
* @param {NonNegativeInteger} o - offset (elements)
* @param {number} fill - sentinel
* @param {string} msg - message
* @returns {Array} entries
*/
function gather( v, w, N, s, o, fill, msg ) {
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

test( 'zlatps.strided: reference battery (x, scale, CNORM; sentinels; layout invariance)', function t() {
	const unit = {
		'pad': 3,
		'sa': 1,
		'oa': 0,
		'sx': 1,
		'ox': 0,
		'sc': 1,
		'oc': 0,
		'fill': 4096.0
	};
	const strided = {
		'pad': 2,
		'sa': 2,
		'oa': 3,
		'sx': 2,
		'ox': 3,
		'sc': 3,
		'oc': 1,
		'fill': BIG_SENTINEL
	};
	let other;
	let base;
	let tc;
	let xs;
	let cs;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		base = solveBattery( tc, unit );
		assert.equal( base.info, 0, tc.name + ': info' );
		assert.ok( Object.is( base.scale, tc.scale ), tc.name + ': scale expected ' + tc.scale + ', got ' + base.scale );
		xs = gather( base.x, 2, tc.N, 1, 0, 4096.0, tc.name + ': x' );
		cs = gather( base.CNORM, 1, tc.N, 1, 0, 4096.0, tc.name + ': CNORM' );
		assert.deepStrictEqual( xs, tc.x, tc.name + ': x' );
		assert.deepStrictEqual( cs, tc.cnorm, tc.name + ': CNORM' );
		other = solveBattery( tc, strided );
		assert.ok( Object.is( other.scale, base.scale ), tc.name + ': strided scale' );
		assert.deepStrictEqual( gather( other.x, 2, tc.N, 2, 3, BIG_SENTINEL, tc.name + ': strided x' ), xs, tc.name + ': strided x' );
		assert.deepStrictEqual( gather( other.CNORM, 1, tc.N, 3, 1, BIG_SENTINEL, tc.name + ': strided CNORM' ), cs, tc.name + ': strided CNORM' );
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

test( 'zlatps: a negative packed stride gives the same x, scale and CNORM as a positive one (ticket 0044)', function t() {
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
		const AP = [];
		let i, j;
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				if ( ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j ) ) {
					AP.push( A[ 2 * ( i + ( j * N ) ) ], A[ ( 2 * ( i + ( j * N ) ) ) + 1 ] );
				}
			}
		}
		const len = AP.length / 2;
		const pos = run( AP, 1, 0 );
		const neg = run( reverseRows( AP, len, 1 ), -1, len - 1 );
		assert.deepStrictEqual( neg, pos, uplo + ' ' + trans + ( ( tiny ) ? ' rescaled' : '' ) );

		function run( Am, s1, o ) {
			const x = new Complex128Array( [ 1, 0.5, -2, 0, 3, -1, -4, 2 ] );
			const scale = new Float64Array( 1 );
			const CNORM = new Float64Array( N );
			zlatps( uplo, trans, 'non-unit', 'no', N, new Complex128Array( Am ), s1, o, x, 1, 0, scale, CNORM, 1, 0 );
			return [ Array.from( reinterpret( x, 0 ) ), scale[ 0 ], Array.from( CNORM ) ];
		}
	}
});

test( 'zlatps: signed zeros at the mixed real/complex products (reference bits)', function t() {
	// gfortran forms AP(ip)*TSCAL and -X(j)*TSCAL as complex products with ( TSCAL, +0 ) (ticket 0152). Off-diagonals near 1e150 force the careful solve; the diagonal's imaginary part is +0 (_p) or -0 (_m).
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
					A = new Complex128Array( ( uplo === 'upper' ) ? [ 2.0, di, 1e150, 0.0, 2.0, di, 1e150, 0.0, -1e150, 0.0, 2.0, di ] : [ 2.0, di, 1e150, 0.0, 1e150, 0.0, 2.0, di, -1e150, 0.0, 2.0, di ] );
					x = new Complex128Array( [ 1.0, -0.0, 2.0, -0.0, 3.0, -0.0 ] );
					scale = new Float64Array( 1 );
					CNORM = new Float64Array( 3 );
					zlatps( uplo, trans, diag, 'no', 3, A, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
					assertReference( reinterpret( x, 0 ), signed_zeros[ key ], key );
				}
			}
		}
	}
});
