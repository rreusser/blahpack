// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgeequ from './../lib/strided.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import diagonal_varied from './fixtures/diagonal_varied.json' with { type: 'json' };
import zero_row from './fixtures/zero_row.json' with { type: 'json' };
import zero_col from './fixtures/zero_col.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nonsquare from './fixtures/nonsquare.json' with { type: 'json' };
import nan_entries from './fixtures/nan_entries.json' with { type: 'json' };
import nan_row from './fixtures/nan_row.json' with { type: 'json' };
import nan_col from './fixtures/nan_col.json' with { type: 'json' };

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

test( 'dgeequ: basic 3x3 well-conditioned matrix', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = basic;
	const A = new Float64Array( [ 4.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.5, 1.0, 2.0 ] );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( r, tc.r, 1e-14, 'r' );
	assertArrayClose( c, tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dgeequ: diagonal matrix with varying scales', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = diagonal_varied;
	const A = new Float64Array( 9 );
	A[ 0 ] = 100.0; A[ 4 ] = 1.0; A[ 8 ] = 0.01;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( r, tc.r, 1e-14, 'r' );
	assertArrayClose( c, tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dgeequ: matrix with zero row returns info=i', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = zero_row;
	const A = new Float64Array( [ 1.0, 0.0, 1.0, 2.0, 0.0, 3.0, 4.0, 0.0, 5.0 ] );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
});

test( 'dgeequ: matrix with zero column returns info=M+j', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = zero_col;
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 4.0, 5.0, 6.0 ] );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( r, tc.r, 1e-14, 'r' );
});

test( 'dgeequ: identity matrix', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = identity;
	const A = new Float64Array( 9 );
	A[ 0 ] = 1.0; A[ 4 ] = 1.0; A[ 8 ] = 1.0;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 3, 3, A, 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( r, tc.r, 1e-14, 'r' );
	assertArrayClose( c, tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dgeequ: quick return M=0', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = m_zero;
	const r = new Float64Array( 0 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 0, 3, new Float64Array( 0 ), 1, 1, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, 0 );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dgeequ: quick return N=0', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = n_zero;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 0 );
	const result = dgeequ( 3, 0, new Float64Array( 0 ), 1, 1, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, 0 );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dgeequ: non-square 2x4 matrix', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nonsquare;
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0 ] );
	const r = new Float64Array( 2 );
	const c = new Float64Array( 4 );
	const result = dgeequ( 2, 4, A, 1, 2, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info );
	assertArrayClose( r, tc.r, 1e-14, 'r' );
	assertArrayClose( c, tc.c, 1e-14, 'c' );
	assertClose( rowcnd[ 0 ], tc.rowcnd, 1e-14, 'rowcnd' );
	assertClose( colcnd[ 0 ], tc.colcnd, 1e-14, 'colcnd' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'dgeequ: NaN entries are skipped by MAX, so R, C and AMAX hold no NaN', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_entries;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 3, 3, new Float64Array( [ 2.0, NaN, 1.0, 1.0, 4.0, NaN, NaN, 1.0, 8.0 ] ), 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info, 'info' );
	assert.deepEqual( Array.from( r ), tc.r, 'r' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.deepEqual( Array.from( c ), tc.c, 'c' );
	assert.equal( rowcnd[ 0 ], tc.rowcnd, 'rowcnd' );
	assert.equal( colcnd[ 0 ], tc.colcnd, 'colcnd' );
});

test( 'dgeequ: a row of only NaN gets R = 0, so info is its index', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_row;
	const r = new Float64Array( 3 );
	const c = new Float64Array( 2 );
	const result = dgeequ( 3, 2, new Float64Array( [ 1.0, NaN, 2.0, 3.0, NaN, 4.0 ] ), 1, 3, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info, 'info' );
	assert.deepEqual( Array.from( r ), tc.r, 'r' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
});

test( 'dgeequ: a column of only NaN gets C = 0, so info is M plus its index', function t() {
	const rowcnd = new Float64Array( 1 );
	const colcnd = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_col;
	const r = new Float64Array( 2 );
	const c = new Float64Array( 3 );
	const result = dgeequ( 2, 3, new Float64Array( [ 1.0, 2.0, NaN, NaN, 3.0, 4.0 ] ), 1, 2, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
	assert.equal( result, tc.info, 'info' );
	assert.deepEqual( Array.from( r ), tc.r, 'r' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.deepEqual( Array.from( c ), tc.c, 'c' );
	assert.equal( rowcnd[ 0 ], tc.rowcnd, 'rowcnd' );
});
