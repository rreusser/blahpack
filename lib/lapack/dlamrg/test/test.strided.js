/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlamrg from './../lib/strided.js';

// FIXTURES //

import fwd_fwd_3_3 from './fixtures/fwd_fwd_3_3.json' with { type: 'json' };
import fwd_bwd_3_3 from './fixtures/fwd_bwd_3_3.json' with { type: 'json' };
import bwd_fwd_3_2 from './fixtures/bwd_fwd_3_2.json' with { type: 'json' };
import bwd_bwd_2_3 from './fixtures/bwd_bwd_2_3.json' with { type: 'json' };
import n1_n1 from './fixtures/n1_n1.json' with { type: 'json' };
import equal from './fixtures/equal.json' with { type: 'json' };
import n4_n1 from './fixtures/n4_n1.json' with { type: 'json' };

// TESTS //

test( 'dlamrg: both forward, 3+3', function t() {
	let i;

	const tc = fwd_fwd_3_3;
	const a = new Float64Array( [ 1.0, 3.0, 5.0, 2.0, 4.0, 6.0 ] );
	const idx = new Int32Array( 6 );
	dlamrg( 3, 3, a, 1, 0, 1, 1, idx, 1, 0 );
	for ( i = 0; i < 6; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});

test( 'dlamrg: first forward, second backward, 3+3', function t() {
	let i;

	const tc = fwd_bwd_3_3;
	const a = new Float64Array( [ 1.0, 3.0, 5.0, 6.0, 4.0, 2.0 ] );
	const idx = new Int32Array( 6 );
	dlamrg( 3, 3, a, 1, 0, 1, -1, idx, 1, 0 );
	for ( i = 0; i < 6; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});

test( 'dlamrg: first backward, second forward, 3+2', function t() {
	let i;

	const tc = bwd_fwd_3_2;
	const a = new Float64Array( [ 5.0, 3.0, 1.0, 2.0, 4.0 ] );
	const idx = new Int32Array( 5 );
	dlamrg( 3, 2, a, 1, 0, -1, 1, idx, 1, 0 );
	for ( i = 0; i < 5; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});

test( 'dlamrg: both backward, 2+3', function t() {
	let i;

	const tc = bwd_bwd_2_3;
	const a = new Float64Array( [ 4.0, 2.0, 6.0, 3.0, 1.0 ] );
	const idx = new Int32Array( 5 );
	dlamrg( 2, 3, a, 1, 0, -1, -1, idx, 1, 0 );
	for ( i = 0; i < 5; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});

test( 'dlamrg: n1=1, n1=1', function t() {
	let i;

	const tc = n1_n1;
	const a = new Float64Array( [ 3.0, 1.0 ] );
	const idx = new Int32Array( 2 );
	dlamrg( 1, 1, a, 1, 0, 1, 1, idx, 1, 0 );
	for ( i = 0; i < 2; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});

test( 'dlamrg: equal elements', function t() {
	let i;

	const tc = equal;
	const a = new Float64Array( [ 2.0, 2.0, 2.0, 2.0 ] );
	const idx = new Int32Array( 4 );
	dlamrg( 2, 2, a, 1, 0, 1, 1, idx, 1, 0 );
	for ( i = 0; i < 4; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});

test( 'dlamrg: n1=4, n2=1', function t() {
	let i;

	const tc = n4_n1;
	const a = new Float64Array( [ 1.0, 3.0, 5.0, 7.0, 4.0 ] );
	const idx = new Int32Array( 5 );
	dlamrg( 4, 1, a, 1, 0, 1, 1, idx, 1, 0 );
	for ( i = 0; i < 5; i++ ) {
		assert.strictEqual( idx[ i ], tc.index[ i ] - 1, 'index[' + i + '] (0-based; the fixture is 1-based)' );
	}
});
