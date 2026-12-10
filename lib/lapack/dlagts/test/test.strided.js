/* eslint-disable no-restricted-syntax */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dlagtf from '../../dlagtf/lib/base.js';
import dlagts from './../lib/strided.js';

// FIXTURES //

import solve_job_m1 from './fixtures/solve_job_m1.json' with { type: 'json' };
import solve_job_m2 from './fixtures/solve_job_m2.json' with { type: 'json' };
import solve_job_1 from './fixtures/solve_job_1.json' with { type: 'json' };
import solve_job_2 from './fixtures/solve_job_2.json' with { type: 'json' };
import n_equals_1 from './fixtures/n_equals_1.json' with { type: 'json' };
import solve_job_1_n2 from './fixtures/solve_job_1_n2.json' with { type: 'json' };
import solve_job_2_n2 from './fixtures/solve_job_2_n2.json' with { type: 'json' };
import solve_job_m2_n2 from './fixtures/solve_job_m2_n2.json' with { type: 'json' };
import solve_job_m1_explicit_tol from './fixtures/solve_job_m1_explicit_tol.json' with { type: 'json' };
import tol_from_b1 from './fixtures/tol_from_b1.json' with { type: 'json' };
import tol_from_b2 from './fixtures/tol_from_b2.json' with { type: 'json' };

// Cases of test/fixtures/dlagts.jsonl printed as hex bit patterns (test/fortran/test_dlagts.f90): A(1) and Y(1) on entry, then Y(1) and TOL on exit.
const BITS_CASES = readFileSync( path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlagts.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	return JSON.parse( line );
}).filter( function hasBits( c ) {
	return c.bits !== void 0;
});

// FUNCTIONS //

/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Runs dlagts with N = 1 on the inputs of a bit-pattern fixture case and asserts INFO, Y and TOL match gfortran bit for bit.
*
* @private
* @param {string} name - fixture case name
* @param {integer} job - job
*/
function checkBitsCase( name, job ) {
	const tc = BITS_CASES.find( function byName( c ) {
		return c.name === name;
	});
	const x = tc.bits.map( fromHex );
	const a = new Float64Array( [ x[ 0 ] ] );
	const y = new Float64Array( [ x[ 1 ] ] );
	const tol = new Float64Array( [ 0.25 ] );
	const info = dlagts( job, 1, a, 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, y, 1, 0, tol ); // eslint-disable-line max-len
	assert.equal( info, tc.info, name + ': info' );
	assert.ok( Object.is( y[ 0 ], x[ 2 ] ), name + ': y: expected ' + x[ 2 ] + ', got ' + y[ 0 ] );
	assert.ok( Object.is( tol[ 0 ], x[ 3 ] ), name + ': tol: expected ' + x[ 3 ] + ', got ' + tol[ 0 ] );
}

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
* SetupFactorization5.
*
* @private
* @returns {*} result
*/
function setupFactorization5() {
	const tol = 0.0;
	const IN = new Int32Array( 5 );
	const a = new Float64Array( [ 4.0, 4.0, 4.0, 4.0, 4.0 ] );
	const b = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const c = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const d = new Float64Array( 3 );

	dlagtf( 5, a, 1, 0, 1.0, b, 1, 0, c, 1, 0, tol, d, 1, 0, IN, 1, 0 );
	return {
		'a': a,
		'b': b,
		'c': c,
		'd': d,
		'IN': IN
	};
}

/**
* SetupFactorization2.
*
* @private
* @returns {*} result
*/
function setupFactorization2() {
	const tol = 0.0;
	const IN = new Int32Array( 2 );
	const a = new Float64Array( [ 5.0, 3.0 ] );
	const b = new Float64Array( [ 2.0 ] );
	const c = new Float64Array( [ 0.5 ] );
	const d = new Float64Array( 1 );

	dlagtf( 2, a, 1, 0, 0.0, b, 1, 0, c, 1, 0, tol, d, 1, 0, IN, 1, 0 );
	return {
		'a': a,
		'b': b,
		'c': c,
		'd': d,
		'IN': IN
	};
}

/**
* SetupFactorization1.
*
* @private
* @returns {*} result
*/
function setupFactorization1() {
	const tol = 0.0;
	const IN = new Int32Array( 1 );
	const a = new Float64Array( [ 3.0 ] );
	const b = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const d = new Float64Array( 1 );

	dlagtf( 1, a, 1, 0, 0.5, b, 1, 0, c, 1, 0, tol, d, 1, 0, IN, 1, 0 );
	return {
		'a': a,
		'b': b,
		'c': c,
		'd': d,
		'IN': IN
	};
}

// TESTS //

test( 'dlagts: solve (T-lambda*I)x=y with perturbation (job=-1)', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_m1;
	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -1, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
	assert.strictEqual( tolOut[ 0 ], tc.tol, 'TOL updated in place (it was <= 0 on entry)' );
});

test( 'dlagts: solve transpose with perturbation (job=-2)', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_m2;
	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -2, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
	assert.strictEqual( tolOut[ 0 ], tc.tol, 'TOL updated in place (it was <= 0 on entry)' );
});

test( 'dlagts: N=0', function t() {
	const tolOut = new Float64Array( 1 );

	const f = setupFactorization5();
	const y = new Float64Array( 1 );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -1, 0, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: solve without perturbation (job=1)', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_1;
	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 1, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: solve transpose without perturbation (job=2)', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_2;
	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 2, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: N=1', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = n_equals_1;
	const f = setupFactorization1();
	const y = new Float64Array( [ 7.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -1, 1, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: job=1 N=2', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_1_n2;
	const f = setupFactorization2();
	const y = new Float64Array( [ 1.0, 2.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 1, 2, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: job=2 N=2', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_2_n2;
	const f = setupFactorization2();
	const y = new Float64Array( [ 1.0, 2.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 2, 2, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: job=-2 N=2', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_m2_n2;
	const f = setupFactorization2();
	const y = new Float64Array( [ 1.0, 2.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -2, 2, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: job=-1 with explicit tol', function t() {
	const tolOut = new Float64Array( 1 );

	const tc = solve_job_m1_explicit_tol;
	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0 ] );
	tolOut[ 0 ] = 1e-8;
	const info = dlagts( -1, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dlagts: throws for invalid job (reference INFO=-1)', function t() {
	const tolOut = new Float64Array( 1 );

	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0 ] );
	tolOut[ 0 ] = 0.0;
	assert.throws( function throws() {
		dlagts( 0, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	}, RangeError );
	tolOut[ 0 ] = 0.0;
	assert.throws( function throws() {
		dlagts( 3, 5, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dlagts: throws RangeError for N<0', function t() {
	const f = setupFactorization5();
	const y = new Float64Array( [ 1.0 ] );
	assert.throws( function() {
		const tolOut = new Float64Array( 1 );
		tolOut[ 0 ] = 0.0;
		dlagts( 1, -1, f.a, 1, 0, f.b, 1, 0, f.c, 1, 0, f.d, 1, 0, f.IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dlagts: pivot swap path, job=1 with IN!=0', function t() {
	const tolOut = new Float64Array( 1 );
	// Construct a system where dlagtf produces IN[k]=1 (pivot swap).
	// a small relative to c triggers piv2 > piv1.
	const IN = new Int32Array( 4 );
	const a = new Float64Array( [ 0.1, 0.1, 0.1, 0.1 ] );
	const b = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const c = new Float64Array( [ 5.0, 5.0, 5.0 ] );
	const d = new Float64Array( 2 );
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	let k, hasSwap;
	dlagtf( 4, a, 1, 0, 0.0, b, 1, 0, c, 1, 0, 0.0, d, 1, 0, IN, 1, 0 );
	hasSwap = false;
	for ( k = 0; k < 3; k++ ) {
		if ( IN[ k ] === 1 ) {
			hasSwap = true;
		}
	}
	assert.ok( hasSwap, 'expected at least one pivot swap' );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 1, 4, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: pivot swap path, job=2 transpose with IN!=0', function t() {
	const tolOut = new Float64Array( 1 );
	const IN = new Int32Array( 4 );
	const a = new Float64Array( [ 0.1, 0.1, 0.1, 0.1 ] );
	const b = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const c = new Float64Array( [ 5.0, 5.0, 5.0 ] );
	const d = new Float64Array( 2 );
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	dlagtf( 4, a, 1, 0, 0.0, b, 1, 0, c, 1, 0, 0.0, d, 1, 0, IN, 1, 0 );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 2, 4, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: pivot swap path, job=-1 with IN!=0', function t() {
	const tolOut = new Float64Array( 1 );
	const IN = new Int32Array( 4 );
	const a = new Float64Array( [ 0.1, 0.1, 0.1, 0.1 ] );
	const b = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const c = new Float64Array( [ 5.0, 5.0, 5.0 ] );
	const d = new Float64Array( 2 );
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	dlagtf( 4, a, 1, 0, 0.0, b, 1, 0, c, 1, 0, 0.0, d, 1, 0, IN, 1, 0 );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -1, 4, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: tol auto-compute when all factors are zero', function t() {
	const tolOut = new Float64Array( 1 );
	// All-zero a/b/c/d -> tol auto-compute yields zero, then falls back to EPS
	const IN = new Int32Array( 5 );
	const a = new Float64Array( 5 ); // all zero
	const b = new Float64Array( 4 );
	const c = new Float64Array( 4 );
	const d = new Float64Array( 3 );
	const y = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 1.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( -1, 5, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	// Perturbation kicks in because all diagonals are zero.
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: overflow at element returns positive info (job=1, ak=0)', function t() {
	const tolOut = new Float64Array( 1 );
	// Construct synthetic factors with a[k]=0 and nonzero RHS -> overflow.
	const IN = new Int32Array( [ 0, 0, 0 ] );
	const a = new Float64Array( [ 1.0, 0.0, 1.0 ] );
	const b = new Float64Array( [ 0.0, 0.0 ] );
	const c = new Float64Array( [ 0.0, 0.0 ] );
	const d = new Float64Array( [ 0.0 ] );
	const y = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 1, 3, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.ok( info > 0, 'overflow detected' );
});

test( 'dlagts: overflow at element returns positive info (job=2, ak=0)', function t() {
	const tolOut = new Float64Array( 1 );
	const IN = new Int32Array( [ 0, 0, 0 ] );
	const a = new Float64Array( [ 1.0, 0.0, 1.0 ] );
	const b = new Float64Array( [ 0.0, 0.0 ] );
	const c = new Float64Array( [ 0.0, 0.0 ] );
	const d = new Float64Array( [ 0.0 ] );
	const y = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 2, 3, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.ok( info > 0, 'overflow detected' );
});

test( 'dlagts: small ak triggers BIGNUM scaling (job=1)', function t() {
	const tolOut = new Float64Array( 1 );
	// |a[k]| < SFMIN with safe RHS magnitude triggers temp*=BIGNUM, ak*=BIGNUM
	const SFMIN = 2.2250738585072014e-308;
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1.0, 0.5 * SFMIN ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1.0, 1e-300 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 1, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: |temp|>absak*BIGNUM triggers overflow (job=1)', function t() {
	const tolOut = new Float64Array( 1 );
	// |a[k]| < 1 but >= SFMIN, |temp| > absak*BIGNUM -> overflow
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1.0, 1e-200 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1.0, 1e200 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 1, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.ok( info > 0, 'overflow detected' );
});

test( 'dlagts: small ak triggers BIGNUM scaling (job=2)', function t() {
	const tolOut = new Float64Array( 1 );
	const SFMIN = 2.2250738585072014e-308;
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 0.5 * SFMIN, 1.0 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1e-300, 1.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 2, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: |temp|>absak*BIGNUM triggers overflow (job=2)', function t() {
	const tolOut = new Float64Array( 1 );
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1e-200, 1.0 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1e200, 1.0 ] );
	tolOut[ 0 ] = 0.0;
	const info = dlagts( 2, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.ok( info > 0, 'overflow detected' );
});

test( 'dlagts: perturbation loop with ak=0 (job=-1)', function t() {
	const tolOut = new Float64Array( 1 );
	// ak=0 with nonzero temp triggers perturbation while-loop branches.
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1.0, 0.0 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1.0, 1.0 ] );
	tolOut[ 0 ] = 1e-10;
	const info = dlagts( -1, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: perturbation loop with small ak (job=-1)', function t() {
	const tolOut = new Float64Array( 1 );
	// |a|<SFMIN -> temp*=BIGNUM, ak*=BIGNUM
	const SFMIN = 2.2250738585072014e-308;
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1.0, 0.5 * SFMIN ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1.0, 1e-300 ] );
	tolOut[ 0 ] = 1e-10;
	const info = dlagts( -1, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: perturbation loop with |temp|>absak*BIGNUM (job=-1)', function t() {
	const tolOut = new Float64Array( 1 );
	// |a|<1 but >=SFMIN with large temp triggers ak += pert; pert *= 2 path
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1.0, 1e-200 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1.0, 1e200 ] );
	tolOut[ 0 ] = 1e-10;
	const info = dlagts( -1, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: perturbation loop with ak=0 (job=-2)', function t() {
	const tolOut = new Float64Array( 1 );
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 0.0, 1.0 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1.0, 1.0 ] );
	tolOut[ 0 ] = 1e-10;
	const info = dlagts( -2, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: perturbation loop with small ak (job=-2)', function t() {
	const tolOut = new Float64Array( 1 );
	const SFMIN = 2.2250738585072014e-308;
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 0.5 * SFMIN, 1.0 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1e-300, 1.0 ] );
	tolOut[ 0 ] = 1e-10;
	const info = dlagts( -2, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: perturbation loop with |temp|>absak*BIGNUM (job=-2)', function t() {
	const tolOut = new Float64Array( 1 );
	const IN = new Int32Array( [ 0, 0 ] );
	const a = new Float64Array( [ 1e-200, 1.0 ] );
	const b = new Float64Array( [ 0.0 ] );
	const c = new Float64Array( [ 0.0 ] );
	const d = new Float64Array( 1 );
	const y = new Float64Array( [ 1e200, 1.0 ] );
	tolOut[ 0 ] = 1e-10;
	const info = dlagts( -2, 2, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tolOut ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
});

test( 'dlagts: PERT = SIGN( TOL, AK ) takes the sign bit of a diagonal A(K) = -0, so the solve divides by -TOL (job=-1, ticket 0153)', function t() {
	checkBitsCase( 'neg_zero_diag_job_m1', -1 );
});

test( 'dlagts: PERT = SIGN( TOL, AK ) takes the sign bit of a diagonal A(K) = -0, so the solve divides by -TOL (job=-2, ticket 0153)', function t() {
	checkBitsCase( 'neg_zero_diag_job_m2', -2 );
});

test( 'dlagts: job=-1 with tol <= 0 takes tol from the largest of A, B(1:N-1), D (largest is B(1), then B(2))', function t() {
	[ [ tol_from_b1, [ 10.0, 1.0 ] ], [ tol_from_b2, [ 1.0, 10.0 ] ] ].forEach( function check( x ) {
		const tc = x[ 0 ];
		const y = new Float64Array( [ 1.0, 2.0, 3.0 ] );
		const tol = new Float64Array( [ 0.0 ] );
		const info = dlagts( -1, 3, new Float64Array( [ 1.0, 1.0, 1.0 ] ), 1, 0, new Float64Array( x[ 1 ] ), 1, 0, new Float64Array( [ 0.5, 0.5 ] ), 1, 0, new Float64Array( [ 0.0 ] ), 1, 0, new Int32Array( 3 ), 1, 0, y, 1, 0, tol ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ': info' );
		assert.deepEqual( Array.from( y ), tc.y, tc.name + ': y' );
		assert.equal( tol[ 0 ], tc.tol, tc.name + ': tol' );
	});
});

test( 'dlagts: reads only the flags IN[0..N-2]; the last entry (dlagtf\'s 0-based small-pivot index, or -1) does not change the solve', function t() {
	const IN0 = new Int32Array( 4 );
	const a = new Float64Array( [ 0.1, 0.1, 0.1, 0.1 ] );
	const b = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const c = new Float64Array( [ 5.0, 5.0, 5.0 ] );
	const d = new Float64Array( 2 );
	let expected;
	let info;
	let last;
	let job;
	let tol;
	let IN;
	let y;
	dlagtf( 4, a, 1, 0, 0.0, b, 1, 0, c, 1, 0, 0.0, d, 1, 0, IN0, 1, 0 );
	assert.ok( IN0[ 3 ] >= -1 && IN0[ 3 ] < 4, 'dlagtf IN[N-1] is 0-based or -1' );
	[ 1, -1, 2, -2 ].forEach( function check( j ) {
		job = j;
		expected = null;
		[ IN0[ 3 ], -1, 0, 3, 99 ].forEach( function variant( v ) {
			last = v;
			IN = new Int32Array( IN0 );
			IN[ 3 ] = last;
			y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
			tol = new Float64Array( [ 1e-3 ] );
			info = dlagts( job, 4, a, 1, 0, b, 1, 0, c, 1, 0, d, 1, 0, IN, 1, 0, y, 1, 0, tol ); // eslint-disable-line max-len
			if ( expected === null ) {
				expected = [ info, Array.from( y ), tol[ 0 ] ];
			} else {
				assert.deepEqual( [ info, Array.from( y ), tol[ 0 ] ], expected, 'job=' + job + ' IN[N-1]=' + last );
			}
		});
	});
});
