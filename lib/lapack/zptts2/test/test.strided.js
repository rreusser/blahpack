// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zptts2 from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import lower_n4_nrhs1 from './fixtures/lower_n4_nrhs1.json' with { type: 'json' };
import upper_n4_nrhs1 from './fixtures/upper_n4_nrhs1.json' with { type: 'json' };
import lower_n4_nrhs3 from './fixtures/lower_n4_nrhs3.json' with { type: 'json' };
import upper_n4_nrhs3 from './fixtures/upper_n4_nrhs3.json' with { type: 'json' };
import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };
import n_eq_1_multi_rhs from './fixtures/n_eq_1_multi_rhs.json' with { type: 'json' };
import n_eq_0 from './fixtures/n_eq_0.json' with { type: 'json' };
import lower_n4_nrhs2 from './fixtures/lower_n4_nrhs2.json' with { type: 'json' };
import upper_n4_nrhs2 from './fixtures/upper_n4_nrhs2.json' with { type: 'json' };
import upper_signed_zeros from './fixtures/upper_signed_zeros.json' with { type: 'json' };
import lower_signed_zeros_nrhs3 from './fixtures/lower_signed_zeros_nrhs3.json' with { type: 'json' };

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

// TESTS //

test( 'zptts2: lower_n4_nrhs1 (IUPLO=0, N=4, NRHS=1)', function t() {
	const tc = lower_n4_nrhs1;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1 ] );
	const B = new Complex128Array( [ 2.0, 1.0, 3.0, -1.0, 1.0, 2.0, 4.0, 0.0 ] );

	zptts2( 0, 4, 1, d, 1, 0, e, 1, 0, B, 1, 4, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: upper_n4_nrhs1 (IUPLO=1, N=4, NRHS=1)', function t() {
	const tc = upper_n4_nrhs1;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1 ] );
	const B = new Complex128Array( [ 2.0, 1.0, 3.0, -1.0, 1.0, 2.0, 4.0, 0.0 ] );

	zptts2( 1, 4, 1, d, 1, 0, e, 1, 0, B, 1, 4, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: lower_n4_nrhs3 (IUPLO=0, N=4, NRHS=3, exercises NRHS>2 path)', function t() {
	const tc = lower_n4_nrhs3;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1 ] );
	const B = new Complex128Array( [
		2.0, 1.0, 3.0, -1.0, 1.0, 2.0, 4.0, 0.0,
		1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0,
		5.0, 3.0, -2.0, 4.0, 3.0, -1.0, 1.0, 1.0
	] );

	zptts2( 0, 4, 3, d, 1, 0, e, 1, 0, B, 1, 4, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: upper_n4_nrhs3 (IUPLO=1, N=4, NRHS=3, exercises NRHS>2 path)', function t() {
	const tc = upper_n4_nrhs3;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1 ] );
	const B = new Complex128Array( [
		2.0, 1.0, 3.0, -1.0, 1.0, 2.0, 4.0, 0.0,
		1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0,
		5.0, 3.0, -2.0, 4.0, 3.0, -1.0, 1.0, 1.0
	] );

	zptts2( 1, 4, 3, d, 1, 0, e, 1, 0, B, 1, 4, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: n_eq_1 (N=1, NRHS=1)', function t() {
	const tc = n_eq_1;
	const d = new Float64Array( [ 3.0 ] );
	const e = new Complex128Array( 0 );
	const B = new Complex128Array( [ 9.0, 6.0 ] );

	zptts2( 0, 1, 1, d, 1, 0, e, 1, 0, B, 1, 1, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: n_eq_1_multi_rhs (N=1, NRHS=2)', function t() {
	const tc = n_eq_1_multi_rhs;
	const d = new Float64Array( [ 4.0 ] );
	const e = new Complex128Array( 0 );
	const B = new Complex128Array( [ 8.0, 4.0, 12.0, -8.0 ] );

	zptts2( 0, 1, 2, d, 1, 0, e, 1, 0, B, 1, 1, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: n_eq_0 (N=0, quick return)', function t() {
	const tc = n_eq_0;
	const d = new Float64Array( [ 4.0 ] );
	const e = new Complex128Array( 0 );
	const B = new Complex128Array( [ 42.0, 7.0 ] );

	zptts2( 0, 0, 1, d, 1, 0, e, 1, 0, B, 1, 1, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: lower_n4_nrhs2 (IUPLO=0, N=4, NRHS=2)', function t() {
	const tc = lower_n4_nrhs2;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1 ] );
	const B = new Complex128Array( [
		2.0, 1.0, 3.0, -1.0, 1.0, 2.0, 4.0, 0.0,
		1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0
	] );

	zptts2( 0, 4, 2, d, 1, 0, e, 1, 0, B, 1, 4, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: upper_n4_nrhs2 (IUPLO=1, N=4, NRHS=2)', function t() {
	const tc = upper_n4_nrhs2;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 5.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1 ] );
	const B = new Complex128Array( [
		2.0, 1.0, 3.0, -1.0, 1.0, 2.0, 4.0, 0.0,
		1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0
	] );

	zptts2( 1, 4, 2, d, 1, 0, e, 1, 0, B, 1, 4, 0 );
	const bv = reinterpret( B, 0 );
	assertArrayClose( Array.from( bv ), tc.b, 1e-14, 'b' );
});

test( 'zptts2: returns B', function t() {
	const d = new Float64Array( [ 4.0, 3.0 ] );
	const e = new Complex128Array( [ 0.5, 0.1 ] );
	const B = new Complex128Array( [ 2.0, 1.0, 3.0, -1.0 ] );

	const result = zptts2( 0, 2, 1, d, 1, 0, e, 1, 0, B, 1, 2, 0 );
	assert.equal( result, B );
});

test( 'zptts2: B(I,J) / D(I) carries the reference zero signs (upper)', function t() {
	const d = new Float64Array( [ -4.0, 2.0 ] );
	const e = new Complex128Array( [ 0.0, 0.0 ] );
	const B = new Complex128Array( [ -0.0, -0.0, 2.0, 2.0 ] );
	zptts2( 1, 2, 1, d, 1, 0, e, 1, 0, B, 1, 2, 0 );
	assertReference( reinterpret( B, 0 ), upper_signed_zeros.b, 'b' );
});

test( 'zptts2: B(I,J) / D(I) carries the reference zero signs (lower, three right hand sides)', function t() {
	const d = new Float64Array( [ -4.0, 2.0 ] );
	const e = new Complex128Array( [ 0.0, 0.0 ] );
	const B = new Complex128Array( [ -0.0, -0.0, 2.0, 2.0, -0.0, -0.0, 2.0, 2.0, -0.0, -0.0, 2.0, 2.0 ] );
	zptts2( 0, 2, 3, d, 1, 0, e, 1, 0, B, 1, 2, 0 );
	assertReference( reinterpret( B, 0 ), lower_signed_zeros_nrhs3.b, 'b' );
});
