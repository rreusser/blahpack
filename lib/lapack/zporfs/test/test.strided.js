
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpotrf from '../../zpotrf/lib/base.js';
import zpotrs from '../../zpotrs/lib/base.js';
import zporfs from './../lib/strided.js';

// FIXTURES //

import basic_upper_3x3 from './fixtures/basic_upper_3x3.json' with { type: 'json' };
import basic_lower_3x3 from './fixtures/basic_lower_3x3.json' with { type: 'json' };
import multi_rhs_3x3 from './fixtures/multi_rhs_3x3.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import safe1_upper from './fixtures/safe1_upper.json' with { type: 'json' };
import safe1_lower from './fixtures/safe1_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Set up a system: factorize A with zpotrf, solve with zpotrs, returns all arrays.
*/
function setupSystem( uplo, aVals, bVals, N, nrhs ) {
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const A = new Complex128Array( aVals );
	const AF = new Complex128Array( aVals );
	const B = new Complex128Array( bVals );
	const X = new Complex128Array( bVals );
	let info;

	// Factorize AF
	info = zpotrf( uplo, N, AF, 1, N, 0 );
	assert.equal( info, 0, 'zpotrf should succeed' );

	// Initial solve: A * X = B
	info = zpotrs( uplo, N, nrhs, AF, 1, N, 0, X, 1, N, 0 );
	assert.equal( info, 0, 'zpotrs should succeed' );

	return {
		A: A,
		AF: AF,
		B: B,
		X: X,
		FERR: FERR,
		BERR: BERR
	};
}

/**
* Call zporfs with standard workspace allocation.
*/
function callZporfs( uplo, N, nrhs, sys ) {
	const WORK = new Complex128Array( 2 * N );
	const RWORK = new Float64Array( N );
	return zporfs( uplo, N, nrhs,
		sys.A, 1, N, 0,
		sys.AF, 1, N, 0,
		sys.B, 1, N, 0,
		sys.X, 1, N, 0,
		sys.FERR, 1, 0,
		sys.BERR, 1, 0,
		WORK, 1, 0,
		RWORK, 1, 0
	);
}


// TESTS //

test( 'zporfs: basic_upper_3x3', function t() {
	const tc = basic_upper_3x3;
	const aVals = [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ];
	const bVals = [ 1, 0, 1, 0, 1, 0 ];
	const sys = setupSystem( 'upper', aVals, bVals, 3, 1 );
	const info = callZporfs( 'upper', 3, 1, sys );
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( sys.X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( sys.FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( sys.BERR ), tc.berr, 'berr' );
});

test( 'zporfs: basic_lower_3x3', function t() {
	const tc = basic_lower_3x3;
	const aVals = [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ];
	const bVals = [ 1, 0, 1, 0, 1, 0 ];
	const sys = setupSystem( 'lower', aVals, bVals, 3, 1 );
	const info = callZporfs( 'lower', 3, 1, sys );
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( sys.X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( sys.FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( sys.BERR ), tc.berr, 'berr' );
});

test( 'zporfs: multi_rhs_3x3', function t() {
	const tc = multi_rhs_3x3;
	const aVals = [ 4, 0, 1, -1, 0, 0, 1, 1, 3, 0, 1, 0, 0, 0, 1, 0, 2, 0 ];
	const bVals = [ 1, 0, 2, 1, 3, 0, 4, 0, 5, -1, 6, 0 ];
	const sys = setupSystem( 'upper', aVals, bVals, 3, 2 );
	const info = callZporfs( 'upper', 3, 2, sys );
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( sys.X, 0 ) ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( sys.FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( sys.BERR ), tc.berr, 'berr' );
});

test( 'zporfs: n_zero', function t() {
	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const AF = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	const info = zporfs( 'upper', 0, 1, A, 1, 1, 0, AF, 1, 1, 0, B, 1, 1, 0, X, 1, 1, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});

test( 'zporfs: nrhs_zero', function t() {
	const tc = nrhs_zero;
	const A = new Complex128Array( 9 );
	const AF = new Complex128Array( 9 );
	const B = new Complex128Array( 3 );
	const X = new Complex128Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 6 );
	const RWORK = new Float64Array( 3 );
	const info = zporfs( 'upper', 3, 0, A, 1, 3, 0, AF, 1, 3, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
	assert.equal( info, tc.info, 'info' );
});

test( 'zporfs: FERR is normalized by max|X| even when no refinement step is taken (scale invariance)', function t() {
	// A = tridiag(1,4,1) (exactly representable), X is the exact solution and B = A*X exactly, so the residual is zero, BERR = 0, and the refinement loop exits on its first pass (LSTRES still holds its initial 3.0). FERR must then be EST / max_i CABS1(X(i)) with LSTRES reset to zero first; since max(CABS1(X)) = 0.75*scale < 3 for scale = 1, a stale LSTRES would divide by 3 instead. Scaling B and X by a power of two scales EST and max|X| identically, so FERR must be invariant.
	const xs = [ 0.25, 0.125, -0.125, 0.25, 0.5, -0.25 ];
	const bs = [ 0.875, 0.75, 0.25, 0.875, 1.875, -0.75 ];
	const ferr = [];
	const berr = [];
	let scale;
	let info;
	let i;
	let k;
	const A = new Complex128Array( [ 4, 0, 1, 0, 0, 0, 1, 0, 4, 0, 1, 0, 0, 0, 1, 0, 4, 0 ] );
	const AF = new Complex128Array( reinterpret( A, 0 ) );
	zpotrf( 'upper', 3, AF, 1, 3, 0 );
	for ( k = 0; k < 2; k++ ) {
		scale = ( k === 0 ) ? 1.0 : 8.0;
		const X = new Complex128Array( 3 );
		const B = new Complex128Array( 3 );
		const xv = reinterpret( X, 0 );
		const bv = reinterpret( B, 0 );
		for ( i = 0; i < 6; i++ ) {
			xv[ i ] = scale * xs[ i ];
			bv[ i ] = scale * bs[ i ];
		}
		const FERR = new Float64Array( 1 );
		const BERR = new Float64Array( 1 );
		const WORK = new Complex128Array( 6 );
		const RWORK = new Float64Array( 3 );
		info = zporfs( 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0, 'info' );
		ferr.push( FERR[ 0 ] );
		berr.push( BERR[ 0 ] );
	}
	assert.equal( berr[ 0 ], 0.0, 'berr (scale 1)' );
	assert.equal( berr[ 1 ], 0.0, 'berr (scale 8)' );
	assert.ok( ferr[ 1 ] > 0.0, 'ferr > 0' );
	assert.ok( Math.abs( ferr[ 0 ] - ferr[ 1 ] ) <= 1e-12 * ferr[ 1 ], 'ferr invariant under scaling: ' + ferr[ 0 ] + ' vs ' + ferr[ 1 ] ); // eslint-disable-line max-len
});

test( 'zporfs: row 2 decoupled with B(2) = 0 takes the SAFE1 branch of BERR (X, BERR and FERR match the reference)', function t() {
	const cases = [ [ 'upper', safe1_upper ], [ 'lower', safe1_lower ] ];
	let FERR;
	let BERR;
	let info;
	let tc;
	let X;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		tc = cases[ i ][ 1 ];
		X = new Complex128Array( tc.x0 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		info = zporfs( cases[ i ][ 0 ], 3, 1, new Complex128Array( tc.a ), 1, 3, 0, new Complex128Array( tc.af ), 1, 3, 0, new Complex128Array( tc.b ), 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 6 ), 1, 0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ' info' );
		assert.deepStrictEqual( Array.from( reinterpret( X, 0 ) ), tc.x, tc.name + ' x' );
		assert.deepStrictEqual( Array.from( BERR ), tc.berr, tc.name + ' berr' );
		assert.ok( Math.abs( FERR[ 0 ] - tc.ferr[ 0 ] ) <= 1e-12 * tc.ferr[ 0 ], tc.name + ' ferr ' + FERR[ 0 ] + ' vs ' + tc.ferr[ 0 ] ); // eslint-disable-line max-len
	}
});
