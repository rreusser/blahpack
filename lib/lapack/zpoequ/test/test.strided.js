

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zpoequ from './../lib/strided.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import diagonal_varied from './fixtures/diagonal_varied.json' with { type: 'json' };
import non_positive_diag from './fixtures/non_positive_diag.json' with { type: 'json' };
import zero_diag from './fixtures/zero_diag.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import nan_diag from './fixtures/nan_diag.json' with { type: 'json' };
import nan_diag_nonpos from './fixtures/nan_diag_nonpos.json' with { type: 'json' };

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

test( 'zpoequ: basic', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = basic;
	// A = [[4, 1+i, 0], [1-i, 9, 1], [0, 1, 16]]
	const A = new Complex128Array( [ 4, 0, 1, -1, 0, 0, 1, 1, 9, 0, 1, 0, 0, 0, 1, 0, 16, 0 ] );
	const s = new Float64Array( 3 );
	const result = zpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( Array.from( s ), tc.s, 1e-14, 's' );
});

test( 'zpoequ: diagonal_varied', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = diagonal_varied;
	// A = diag(100, 1, 0.25)
	const A = new Complex128Array( [ 100, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0.25, 0 ] );
	const s = new Float64Array( 3 );
	const result = zpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( Array.from( s ), tc.s, 1e-14, 's' );
});

test( 'zpoequ: non_positive_diag', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = non_positive_diag;
	// A has diag [4, -1, 9]
	const A = new Complex128Array( [ 4, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 9, 0 ] );
	const s = new Float64Array( 3 );
	const result = zpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'zpoequ: zero_diag', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = zero_diag;
	// A has diag [4, 0, 9]
	const A = new Complex128Array( [ 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 9, 0 ] );
	const s = new Float64Array( 3 );
	const result = zpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
});

test( 'zpoequ: n_zero', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const s = new Float64Array( 1 );
	const result = zpoequ( 0, A, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
});

test( 'zpoequ: n_one', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = n_one;
	const A = new Complex128Array( [ 25, 0 ] );
	const s = new Float64Array( 1 );
	const result = zpoequ( 1, A, 1, 1, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( Array.from( s ), tc.s, 1e-14, 's' );
});

test( 'zpoequ: identity', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = identity;
	const A = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] );
	const s = new Float64Array( 3 );
	const result = zpoequ( 3, A, 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assertClose( scond[ 0 ], tc.scond, 1e-14, 'scond' );
	assertClose( amax[ 0 ], tc.amax, 1e-14, 'amax' );
	assertArrayClose( Array.from( s ), tc.s, 1e-14, 's' );
});

test( 'zpoequ: NaN on the diagonal, first and third, is skipped by MIN and MAX', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag;
	const s = new Float64Array( 4 );
	let i;
	const result = zpoequ( 4, new Complex128Array( [ NaN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, NaN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 9.0, 0.0 ] ), 1, 4, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
	assert.equal( scond[ 0 ], tc.scond, 'scond' );
	for ( i = 0; i < tc.s.length; i++ ) {
		if ( tc.s_nan[ i ] ) {
			assert.ok( Number.isNaN( s[ i ] ), 's[' + i + '] is NaN' );
		} else {
			assert.equal( s[ i ], tc.s[ i ], 's[' + i + ']' );
		}
	}
});

test( 'zpoequ: NaN first, then a negative diagonal entry: info is its index', function t() {
	const scond = new Float64Array( 1 );
	const amax = new Float64Array( 1 );
	const tc = nan_diag_nonpos;
	const s = new Float64Array( 3 );
	const result = zpoequ( 3, new Complex128Array( [ NaN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0 ] ), 1, 3, 0, s, 1, 0, scond, amax );
	assert.equal( result, tc.info, 'info' );
	assert.equal( amax[ 0 ], tc.amax, 'amax' );
});
