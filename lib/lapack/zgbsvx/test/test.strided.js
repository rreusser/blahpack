/* eslint-disable no-restricted-syntax, max-lines-per-function, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgbsvx from './../lib/strided.js';
import { strided as zgbsvxStrided } from './../lib/index.js';
import { assertReference } from '../../../../test/harness/exact.js';
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };
import factored_equed_both_notrans from './fixtures/factored_equed_both_notrans.json' with { type: 'json' };
import factored_equed_both_conjtrans from './fixtures/factored_equed_both_conjtrans.json' with { type: 'json' };
import singular_nan_below_pivot from './fixtures/singular_nan_below_pivot.json' with { type: 'json' };
import bad_scale_row_zero from './fixtures/bad_scale_row_zero.json' with { type: 'json' };
import bad_scale_row_negative from './fixtures/bad_scale_row_negative.json' with { type: 'json' };
import bad_scale_col_zero from './fixtures/bad_scale_col_zero.json' with { type: 'json' };
import bad_scale_col_negative from './fixtures/bad_scale_col_negative.json' with { type: 'json' };
import bad_scale_both from './fixtures/bad_scale_both.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_equil from './fixtures/nrhs_zero_equil.json' with { type: 'json' };
import n_zero_nrhs2 from './fixtures/n_zero_nrhs2.json' with { type: 'json' };


// FUNCTIONS //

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
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Creates workspace arrays for zgbsvx.
*
* @private
* @param {NonNegativeInteger} n - matrix order
* @returns {Object} workspace arrays
*/
function makeWork( n ) {
	return {
		'WORK': new Complex128Array( 2 * Math.max( 1, n ) ),
		'RWORK': new Float64Array( Math.max( 1, n ) )
	};
}

/**
* Stores a dense complex matrix into band storage format.
*
* @private
* @param {Float64Array} dense - dense matrix data (interleaved re/im, col-major N-by-N)
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} kl - number of subdiagonals
* @param {NonNegativeInteger} ku - number of superdiagonals
* @returns {Complex128Array} band matrix in band storage (KL+KU+1 by N)
*/
function denseToGB( dense, N, kl, ku ) {
	let bandRow, di, bi, i, j;

	const nRows = kl + ku + 1;
	const AB = new Float64Array( (2 * nRows) * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = Math.max( 0, j-ku ); i < Math.min( N, j+kl+1 ); i++ ) {
			bandRow = (ku + i) - j;
			di = 2 * (i + (j * N));
			bi = 2 * (bandRow + (j * nRows));
			AB[ bi ] = dense[ di ];
			AB[ bi + 1 ] = dense[ di + 1 ];
		}
	}
	return new Complex128Array( AB );
}

/**
* Performs band-matrix-vector multiply: b = AB * x (using dense interpretation).
*
* @private
* @param {Float64Array} dense - N-by-N dense complex data (interleaved re/im, col-major)
* @param {Array} xdata - interleaved re/im values for x (length 2*N)
* @param {NonNegativeInteger} N - matrix order
* @returns {Float64Array} b (interleaved re/im, length 2*N)
*/
function zmatvec( dense, xdata, N ) {
	let are, aim, xre, xim, i, j;

	const b = new Float64Array( 2 * N );
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			are = dense[ 2 * (i + (j * N)) ];
			aim = dense[ (2 * (i + (j * N))) + 1 ];
			xre = xdata[ 2 * j ];
			xim = xdata[ (2 * j) + 1 ];
			b[ 2 * i ] += (are * xre) - (aim * xim);
			b[ (2 * i) + 1 ] += (are * xim) + (aim * xre);
		}
	}
	return b;
}

/**
* Performs band-matrix-conjugate-transpose-vector multiply: b = AB^H * x.
*
* @private
* @param {Float64Array} dense - N-by-N dense complex data
* @param {Array} xdata - interleaved re/im values for x
* @param {NonNegativeInteger} N - matrix order
* @returns {Float64Array} b (interleaved re/im, length 2*N)
*/
function zmatvecH( dense, xdata, N ) {
	let are, aim, xre, xim, i, j;

	const b = new Float64Array( 2 * N );
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			are = dense[ 2 * (j + (i * N)) ];
			aim = -dense[ (2 * (j + (i * N))) + 1 ];
			xre = xdata[ 2 * j ];
			xim = xdata[ (2 * j) + 1 ];
			b[ 2 * i ] += (are * xre) - (aim * xim);
			b[ (2 * i) + 1 ] += (are * xim) + (aim * xre);
		}
	}
	return b;
}


// FIXTURES //

// 4x4 tridiagonal complex test matrix (KL=1, KU=1) stored as dense col-major
// A = [ (4,1)  (1,-1)  0      0     ]
//     [ (1,0.5)(3,2)  (1,-0.5) 0     ]
//     [ 0      (0.5,0)(2,1)  (1,0.3) ]
//     [ 0      0      (0.5,0)(3,-1)  ]
const N = 4;
const KL = 1;
const KU = 1;
const A_DENSE = new Float64Array([
	// Col 0
	4,
	1,
	1,
	0.5,
	0,
	0,
	0,
	0,

	// Col 1
	1,
	-1,
	3,
	2,
	0.5,
	0,
	0,
	0,

	// Col 2
	0,
	0,
	1,
	-0.5,
	2,
	1,
	0.5,
	0,

	// Col 3
	0,
	0,
	0,
	0,
	1,
	0.3,
	3,
	-1
]);


// TESTS //

test( 'zgbsvx: main export is a function', function t() {
	assert.strictEqual( typeof zgbsvx, 'function' );
});

test( 'zgbsvx: fact=not-factored, trans=no-transpose', function t() {
	const rcond = new Float64Array( 1 );

	const nrhs = 1;
	const nRows = KL + KU + 1;
	const AB = denseToGB( A_DENSE, N, KL, KU );
	const AFB = new Complex128Array( ( (2 * KL) + KU + 1 ) * N );
	const IPIV = new Int32Array( N );
	const r = new Float64Array( N );
	const c = new Float64Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( N );
	const bData = zmatvec( A_DENSE, [ 1, 0, 1, 0, 1, 0, 1, 0 ], N );
	const B = new Complex128Array( bData );
	const X = new Complex128Array( N * nrhs );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'no-transpose', N, KL, KU, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * KL) + KU + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( equed[ 0 ], 'none' );
	const Xv = reinterpret( X, 0 );
	assertArrayClose( toArray( Xv ), [ 1, 0, 1, 0, 1, 0, 1, 0 ], 1e-12, 'x' );
	assert.ok( rcond[ 0 ] > 0, 'rcond > 0' );
	assert.ok( w.RWORK[ 0 ] > 0, 'rpvgrw > 0' );
});

test( 'zgbsvx: fact=not-factored, trans=conjugate-transpose', function t() {
	const rcond = new Float64Array( 1 );

	const nrhs = 1;
	const nRows = KL + KU + 1;
	const AB = denseToGB( A_DENSE, N, KL, KU );
	const AFB = new Complex128Array( ( (2 * KL) + KU + 1 ) * N );
	const IPIV = new Int32Array( N );
	const r = new Float64Array( N );
	const c = new Float64Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( N );
	const bData = zmatvecH( A_DENSE, [ 1, 0, 1, 0, 1, 0, 1, 0 ], N );
	const B = new Complex128Array( bData );
	const X = new Complex128Array( N * nrhs );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'conjugate-transpose', N, KL, KU, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * KL) + KU + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( equed[ 0 ], 'none' );
	const Xv = reinterpret( X, 0 );
	assertArrayClose( toArray( Xv ), [ 1, 0, 1, 0, 1, 0, 1, 0 ], 1e-12, 'x' );
	assert.ok( rcond[ 0 ] > 0, 'rcond > 0' );
});

test( 'zgbsvx: fact=equilibrate', function t() {
	const rcond = new Float64Array( 1 );

	const n = 3;
	const kl = 1;
	const ku = 1;
	const nrhs = 1;
	const nRows = kl + ku + 1;
	const dense = new Float64Array([
		// Col 0         col 1         col 2
		1e6,
		0,
		1,
		0,
		0,
		0,
		1,
		0,
		1e-3,
		0,
		1,
		0,
		0,
		0,
		1,
		0,
		1e3,
		0
	]);
	const AB = denseToGB( dense, n, kl, ku );
	const AFB = new Complex128Array( ( (2 * kl) + ku + 1 ) * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const B = new Complex128Array( [ 1e6 + 1, 0, 1.001 + 1, 0, 1 + 1e3, 0 ] );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgbsvx( 'equilibrate', 'no-transpose', n, kl, ku, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * kl) + ku + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const Xv = reinterpret( X, 0 );
	assertArrayClose( toArray( Xv ), [ 1, 0, 1, 0, 1, 0 ], 1e-4, 'x' );
	assert.ok( rcond[ 0 ] > 0, 'rcond > 0' );
});

test( 'zgbsvx: fact=factored (reuse factorization)', function t() {
	const rcond = new Float64Array( 1 );
	const rcondOut = new Float64Array( 1 );
	let bData, AB, B, X;

	const nrhs = 1;
	const nRows = KL + KU + 1;
	AB = denseToGB( A_DENSE, N, KL, KU );
	const AFB = new Complex128Array( ( (2 * KL) + KU + 1 ) * N );
	const IPIV = new Int32Array( N );
	const r = new Float64Array( N );
	const c = new Float64Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( N );
	bData = zmatvec( A_DENSE, [ 1, 0, 1, 0, 1, 0, 1, 0 ], N );
	B = new Complex128Array( bData );
	X = new Complex128Array( N * nrhs );
	const equed = [ 'none' ];
	zgbsvx( 'not-factored', 'no-transpose', N, KL, KU, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * KL) + KU + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	AB = denseToGB( A_DENSE, N, KL, KU );
	bData = zmatvec( A_DENSE, [ 2, 1, -1, 0.5, 0.5, -0.5, 1, 1 ], N );
	B = new Complex128Array( bData );
	X = new Complex128Array( N * nrhs );
	const equed2 = [ 'none' ];
	zgbsvx( 'factored', 'no-transpose', N, KL, KU, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * KL) + KU + 1, 0, IPIV, 1, 0, equed2, r, 1, 0, c, 1, 0, B, 1, N, 0, X, 1, N, 0, rcondOut, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	const Xv = reinterpret( X, 0 );
	assertArrayClose( toArray( Xv ), [ 2, 1, -1, 0.5, 0.5, -0.5, 1, 1 ], 1e-12, 'x' ); // eslint-disable-line max-len
	assert.ok( rcondOut[ 0 ] > 0, 'rcond > 0' );
});

test( 'zgbsvx: singular matrix', function t() {
	const rcond = new Float64Array( 1 );

	const n = 3;
	const kl = 1;
	const ku = 1;
	const nrhs = 1;
	const nRows = kl + ku + 1;
	const dense = new Float64Array([
		// Col 0
		1,
		0,
		1,
		0,
		0,
		0,

		// Col 1
		2,
		0,
		2,
		0,
		1,
		0,

		// Col 2
		0,
		0,
		0,
		0,
		1,
		0
	]);
	const AB = denseToGB( dense, n, kl, ku );
	const AFB = new Complex128Array( ( (2 * kl) + ku + 1 ) * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const B = new Complex128Array( [ 1, 0, 2, 0, 3, 0 ] );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'no-transpose', n, kl, ku, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * kl) + ku + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.ok( info > 0, 'info > 0 for singular matrix' );
	assert.equal( rcond[ 0 ], 0.0 );
});

test( 'zgbsvx: N=0 sets RCOND=1 and RPVGRW=1', function t() {
	const rcond = new Float64Array( 1 );

	const AB = new Complex128Array( 1 );
	const AFB = new Complex128Array( 1 );
	const IPIV = new Int32Array( 1 );
	const r = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const B = new Complex128Array( 1 );
	const X = new Complex128Array( 1 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Complex128Array( 2 );
	const RWORK = new Float64Array( 1 );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'no-transpose', 0, 0, 0, 1, AB, 1, 1, 0, AFB, 1, 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 1, 0, X, 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.equal( rcond[ 0 ], 1.0 );
	assert.equal( RWORK[ 0 ], 1.0, 'RPVGRW' );
});

test( 'zgbsvx: multiple right-hand sides', function t() {
	const rcond = new Float64Array( 1 );
	let i;

	const nrhs = 2;
	const nRows = KL + KU + 1;
	const AB = denseToGB( A_DENSE, N, KL, KU );
	const AFB = new Complex128Array( ( (2 * KL) + KU + 1 ) * N );
	const IPIV = new Int32Array( N );
	const r = new Float64Array( N );
	const c = new Float64Array( N );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( N );
	const b1 = zmatvec( A_DENSE, [ 1, 0, 1, 0, 1, 0, 1, 0 ], N );
	const b2 = zmatvec( A_DENSE, [ 2, 1, -1, 0.5, 0.5, -0.5, 1, 1 ], N );
	const bData = new Float64Array( (2 * N) * nrhs );
	for ( i = 0; i < 2 * N; i++ ) {
		bData[ i ] = b1[ i ];
		bData[ (2 * N) + i ] = b2[ i ];
	}
	const B = new Complex128Array( bData );
	const X = new Complex128Array( N * nrhs );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'no-transpose', N, KL, KU, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * KL) + KU + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const Xv = reinterpret( X, 0 );
	assertArrayClose( toArray( Xv ), [
		1,
		0,
		1,
		0,
		1,
		0,
		1,
		0,
		2,
		1,
		-1,
		0.5,
		0.5,
		-0.5,
		1,
		1
	], 1e-12, 'x' );
	assert.ok( rcond[ 0 ] > 0, 'rcond > 0' );
});

test( 'zgbsvx: fact=equilibrate, trans=conjugate-transpose', function t() {
	const rcond = new Float64Array( 1 );

	const n = 3;
	const kl = 1;
	const ku = 1;
	const nrhs = 1;
	const nRows = kl + ku + 1;
	const dense = new Float64Array([
		1e6,
		0,
		1,
		0,
		0,
		0,
		1,
		0,
		1e-3,
		0,
		1,
		0,
		0,
		0,
		1,
		0,
		1e3,
		0
	]);
	const AB = denseToGB( dense, n, kl, ku );
	const AFB = new Complex128Array( ( (2 * kl) + ku + 1 ) * n );
	const IPIV = new Int32Array( n );
	const r = new Float64Array( n );
	const c = new Float64Array( n );
	const FERR = new Float64Array( nrhs );
	const BERR = new Float64Array( nrhs );
	const w = makeWork( n );
	const B = new Complex128Array( [ 1e6 + 1, 0, 1.001 + 1, 0, 1 + 1e3, 0 ] );
	const X = new Complex128Array( n * nrhs );
	const equed = [ 'none' ];
	const info = zgbsvx( 'equilibrate', 'conjugate-transpose', n, kl, ku, nrhs, AB, 1, nRows, 0, AFB, 1, (2 * kl) + ku + 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, n, 0, X, 1, n, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.ok( rcond[ 0 ] > 0, 'rcond > 0' );
});

test( 'zgbsvx: strided interface', function t() {
	assert.strictEqual( typeof zgbsvxStrided, 'function' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zgbsvx: COMPLEX MODULUS (ticket 0146): the singular pivot growth matches the reference bit for bit', function t() {
	// A = [ p 0 ; z0 0 ] with p = a(1+i), a = 2.21e57: the pivot is p (larger |re|+|im|) but |z0| > |p|, so RPVGRW = |z0| / |p|, with |z0| the reference's ABS (libm hypot)
	const fixtureFile = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zgbsvx.jsonl' );
	const tc = JSON.parse( readFileSync( fixtureFile, 'utf8' ).trim().split( '\n' )[ 0 ] );
	const AB = new Complex128Array( [ 2.21e57, 2.21e57, 2.6925073999222928e+57, 1.6816266569090004e+57, 0.0, 0.0, 0.0, 0.0 ] ); // eslint-disable-line max-len
	const AFB = new Complex128Array( 6 );
	const IPIV = new Int32Array( 2 );
	const rcond = new Float64Array( 1 );
	const r = new Float64Array( 2 );
	const c = new Float64Array( 2 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const w = makeWork( 2 );
	const B = new Complex128Array( [ 1.0, 0.0, 1.0, 0.0 ] );
	const X = new Complex128Array( 2 );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'no-transpose', 2, 1, 0, 1, AB, 1, 2, 0, AFB, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 2, 0, X, 1, 2, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( tc.name, 'modulus_singular_rpvgrw' );
	assert.equal( info, tc.info );
	assert.ok( Object.is( w.RWORK[ 0 ], tc.rpvgrw ), 'rpvgrw: expected ' + tc.rpvgrw + ', got ' + w.RWORK[ 0 ] );
	assert.ok( Object.is( rcond[ 0 ], tc.rcond ), 'rcond' );
});

test( 'zgbsvx: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// A is -I, already equilibrated and factored, so the solve leaves signed zeros in X (refinement makes no correction); gfortran scales by the complex ( s, +0 ).
	const Z = [ 1, -0, -0, -1, -0, 1, -1, 0, 2, -3, -0, -2 ];
	const r = new Float64Array( [ 0.5, 4.0, 2.0 ] );
	const c = new Float64Array( [ 2.0, 0.25, 3.0 ] );
	const IPIV = new Int32Array( [ 0, 1, 2 ] );
	const WORK = new Complex128Array( 20 );
	const RWORK = new Float64Array( 20 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const rcond = new Float64Array( 1 );
	let equed;
	let info;
	let B;
	let X;

	B = new Complex128Array( Z );
	X = new Complex128Array( 6 );
	equed = [ 'both' ];
	info = zgbsvx( 'factored', 'no-transpose', 3, 0, 0, 2, new Complex128Array( [ -1, 0, -1, 0, -1, 0 ] ), 1, 1, 0, new Complex128Array( [ -1, 0, -1, 0, -1, 0 ] ), 1, 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, signed_zeros.info_notrans );
	assertReference( reinterpret( B, 0 ), signed_zeros.b_notrans, 'b_notrans' );
	assertReference( reinterpret( X, 0 ), signed_zeros.x_notrans, 'x_notrans' );

	B = new Complex128Array( Z );
	X = new Complex128Array( 6 );
	equed = [ 'both' ];
	info = zgbsvx( 'factored', 'conjugate-transpose', 3, 0, 0, 2, new Complex128Array( [ -1, 0, -1, 0, -1, 0 ] ), 1, 1, 0, new Complex128Array( [ -1, 0, -1, 0, -1, 0 ] ), 1, 1, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, signed_zeros.info_trans );
	assertReference( reinterpret( B, 0 ), signed_zeros.b_trans, 'b_trans' );
	assertReference( reinterpret( X, 0 ), signed_zeros.x_trans, 'x_trans' );
});

test( 'zgbsvx: fact=factored, EQUED=both, ROWCND and COLCND from the supplied R and C (reference, each trans)', function t() { // eslint-disable-line max-len
	const cases = [ [ 'no-transpose', factored_equed_both_notrans ], [ 'conjugate-transpose', factored_equed_both_conjtrans ] ]; // eslint-disable-line max-len
	let rcond;
	let equed;
	let IPIV;
	let FERR;
	let BERR;
	let info;
	let AFB;
	let AB;
	let tc;
	let w;
	let X;
	let j;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ][ 1 ];

		// Band storage (3 by 4): super (0.5-i), diag (4+i), sub (-1+0.5i)
		AB = new Complex128Array( 3 * 4 );
		for ( j = 0; j < 4; j++ ) {
			if ( j > 0 ) {
				AB.set( [ 0.5, -1.0 ], 3 * j );
			}
			AB.set( [ 4.0, 1.0 ], ( 3 * j ) + 1 );
			if ( j < 3 ) {
				AB.set( [ -1.0, 0.5 ], ( 3 * j ) + 2 );
			}
		}
		AFB = new Complex128Array( 4 * 4 );
		IPIV = new Int32Array( 4 );
		w = makeWork( 4 );
		zgbsvx( 'not-factored', 'no-transpose', 4, 1, 1, 1, AB, 1, 3, 0, AFB, 1, 4, 0, IPIV, 1, 0, [ 'none' ], new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0, new Complex128Array( [ 1, 0, 1, 0, 1, 0, 1, 0 ] ), 1, 4, 0, new Complex128Array( 4 ), 1, 4, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len

		// Smallest and largest scale factors are not the first ones:
		X = new Complex128Array( 4 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		rcond = new Float64Array( 1 );
		equed = [ 'both' ];
		w = makeWork( 4 );
		info = zgbsvx( 'factored', cases[ k ][ 0 ], 4, 1, 1, 1, AB, 1, 3, 0, AFB, 1, 4, 0, IPIV, 1, 0, equed, new Float64Array( [ 0.5, 4, 0.25, 2 ] ), 1, 0, new Float64Array( [ 3, 0.125, 8, 1 ] ), 1, 0, new Complex128Array( [ 5, 1, -8, 2, 0.5, -3, 16, 0.25 ] ), 1, 4, 0, X, 1, 4, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info );
		assert.equal( equed[ 0 ], 'both' );
		assertArrayClose( toArray( reinterpret( X, 0 ) ), tc.x, 1e-12, 'x' );
		assertArrayClose( toArray( FERR ), tc.ferr, 1e-12, 'ferr' );
		assertArrayClose( toArray( BERR ), tc.berr, 1e-12, 'berr' );
		assertClose( rcond[ 0 ], tc.rcond, 1e-12, 'rcond' );
		assertClose( w.RWORK[ 0 ], tc.rpvgrw, 1e-12, 'rpvgrw' );
	}
});

test( 'zgbsvx: zero pivot with a NaN below it in A: the reciprocal pivot growth ignores the NaN (reference)', function t() { // eslint-disable-line max-len
	const tc = singular_nan_below_pivot;
	const AB = new Complex128Array( [ 0, 0, 1, 0, 2, 0, 1, 0, 2, 0, NaN, 0, 1, 0, 1, 0, 0, 0 ] ); // eslint-disable-line max-len
	const rcond = new Float64Array( 1 );
	const w = makeWork( 3 );
	const info = zgbsvx( 'not-factored', 'no-transpose', 3, 1, 1, 1, AB, 1, 3, 0, new Complex128Array( 4 * 3 ), 1, 4, 0, new Int32Array( 3 ), 1, 0, [ 'none' ], new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 0, new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( rcond[ 0 ], tc.rcond );
	assert.equal( tc.rpvgrw_nan, 0 );
	assert.equal( w.RWORK[ 0 ], tc.rpvgrw );
});

/**
* Returns the 4-by-4 complex tridiagonal test matrix (super 0.5-i, diag 4+i, sub -1+0.5i) in band storage (3 by 4).
*
* @private
* @returns {Complex128Array} band matrix
*/
function tridiagGB() {
	const AB = new Complex128Array( 3 * 4 );
	let j;
	for ( j = 0; j < 4; j++ ) {
		if ( j > 0 ) {
			AB.set( [ 0.5, -1.0 ], 3 * j );
		}
		AB.set( [ 4.0, 1.0 ], ( 3 * j ) + 1 );
		if ( j < 3 ) {
			AB.set( [ -1.0, 0.5 ], ( 3 * j ) + 2 );
		}
	}
	return AB;
}

/**
* Returns the 4-by-4 complex asymmetric test matrix in band storage (3 by 4), with row 2 scaled by `s2` and row 3 by `s3`.
*
* @private
* @param {number} s2 - scale factor for the second row
* @param {number} s3 - scale factor for the third row
* @returns {Complex128Array} band matrix
*/
function asymmetricGB( s2, s3 ) {
	return new Complex128Array( [
		0, 0, 2, 1, 1 * s2, -1 * s2,
		3, 1, 5 * s2, 0 * s2, 1 * s3, 2 * s3,
		2 * s2, -1 * s2, 4 * s3, -1 * s3, 2, 0,
		3 * s3, 0.5 * s3, 6, 2, 0, 0
	] );
}

test( 'zgbsvx: fact=factored with a scale factor that is not positive returns INFO = -13 (R) or -14 (C) and touches nothing (reference)', function t() { // eslint-disable-line max-len
	const cases = [ [ bad_scale_row_zero, 'row' ], [ bad_scale_row_negative, 'row' ], [ bad_scale_col_zero, 'column' ], [ bad_scale_col_negative, 'column' ], [ bad_scale_both, 'both' ] ]; // eslint-disable-line max-len
	let rcond;
	let equed;
	let IPIV;
	let FERR;
	let BERR;
	let info;
	let AFB;
	let AB;
	let tc;
	let w;
	let B;
	let X;
	let r;
	let c;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ][ 0 ];
		AB = tridiagGB();
		AFB = new Complex128Array( 4 * 4 );
		IPIV = new Int32Array( 4 );
		w = makeWork( 4 );
		info = zgbsvx( 'not-factored', 'no-transpose', 4, 1, 1, 1, AB, 1, 3, 0, AFB, 1, 4, 0, IPIV, 1, 0, [ 'none' ], new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0, new Complex128Array( [ 1, 0, 1, 0, 1, 0, 1, 0 ] ), 1, 4, 0, new Complex128Array( 4 ), 1, 4, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, 0 );

		r = new Float64Array( tc.r );
		c = new Float64Array( tc.c );
		B = new Complex128Array( [ 5, 1, -8, 2, 0.5, -3, 16, 0.25 ] );
		X = new Complex128Array( [ -7, -7, -7, -7, -7, -7, -7, -7 ] );
		FERR = new Float64Array( [ -7 ] );
		BERR = new Float64Array( [ -7 ] );
		rcond = new Float64Array( [ -7 ] );
		equed = [ cases[ k ][ 1 ] ];
		w = makeWork( 4 );
		w.RWORK.fill( -7 );
		info = zgbsvx( 'factored', 'no-transpose', 4, 1, 1, 1, AB, 1, 3, 0, AFB, 1, 4, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 4, 0, X, 1, 4, 0, rcond, FERR, 1, 0, BERR, 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ': info' );
		assert.equal( equed[ 0 ], cases[ k ][ 1 ], tc.name + ': equed' );
		assert.deepEqual( toArray( reinterpret( X, 0 ) ), tc.x, tc.name + ': x' );
		assert.deepEqual( toArray( FERR ), tc.ferr, tc.name + ': ferr' );
		assert.deepEqual( toArray( BERR ), tc.berr, tc.name + ': berr' );
		assert.equal( rcond[ 0 ], tc.rcond, tc.name + ': rcond' );
		assert.equal( w.RWORK[ 0 ], tc.rpvgrw, tc.name + ': RWORK(1)' );
		assert.deepEqual( toArray( reinterpret( B, 0 ) ), tc.b, tc.name + ': b' );
		assert.deepEqual( toArray( r ), tc.r, tc.name + ': r' );
		assert.deepEqual( toArray( c ), tc.c, tc.name + ': c' );
		assert.deepEqual( toArray( reinterpret( AFB, 0 ) ), tc.afb, tc.name + ': afb' );
	}
});

test( 'zgbsvx: NRHS=0, fact=not-factored factors A and sets RCOND and RPVGRW (reference)', function t() { // eslint-disable-line max-len
	const tc = nrhs_zero;
	const AB = asymmetricGB( 1.0, 1.0 );
	const AFB = new Complex128Array( 4 * 4 );
	const IPIV = new Int32Array( 4 );
	const rcond = new Float64Array( [ -7 ] );
	const equed = [ 'none' ];
	const w = makeWork( 4 );
	const info = zgbsvx( 'not-factored', 'no-transpose', 4, 1, 1, 0, AB, 1, 3, 0, AFB, 1, 4, 0, IPIV, 1, 0, equed, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0, new Complex128Array( 4 ), 1, 4, 0, new Complex128Array( 4 ), 1, 4, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], 'none' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertClose( w.RWORK[ 0 ], tc.rpvgrw, 1e-14, 'rpvgrw' );
	assertArrayClose( toArray( reinterpret( AFB, 0 ) ), tc.afb, 1e-14, 'afb' );
	assert.deepEqual( toArray( IPIV ), tc.ipiv.map( function sub( v ) {
		return v - 1;
	}), 'ipiv' );
});

test( 'zgbsvx: NRHS=0, fact=equilibrate equilibrates, factors A and sets RCOND and RPVGRW (reference)', function t() { // eslint-disable-line max-len
	const tc = nrhs_zero_equil;
	const AB = asymmetricGB( 1.0e4, 1.0e-3 );
	const AFB = new Complex128Array( 4 * 4 );
	const IPIV = new Int32Array( 4 );
	const r = new Float64Array( 4 );
	const c = new Float64Array( 4 );
	const rcond = new Float64Array( [ -7 ] );
	const equed = [ 'none' ];
	const w = makeWork( 4 );
	const info = zgbsvx( 'equilibrate', 'no-transpose', 4, 1, 1, 0, AB, 1, 3, 0, AFB, 1, 4, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, new Complex128Array( 4 ), 1, 4, 0, new Complex128Array( 4 ), 1, 4, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, w.WORK, 1, 0, w.RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( tc.equed, 'R' );
	assert.equal( equed[ 0 ], 'row' );
	assertArrayClose( toArray( r ), tc.r, 1e-14, 'r' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
	assertArrayClose( toArray( reinterpret( AB, 0 ) ), tc.ab, 1e-14, 'ab' );
	assertArrayClose( toArray( reinterpret( AFB, 0 ) ), tc.afb, 1e-14, 'afb' );
	assert.deepEqual( toArray( IPIV ), tc.ipiv.map( function sub( v ) {
		return v - 1;
	}), 'ipiv' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertClose( w.RWORK[ 0 ], tc.rpvgrw, 1e-14, 'rpvgrw' );
});

test( 'zgbsvx: N=0, NRHS=2 sets RCOND=1, RPVGRW=1 and zeroes FERR and BERR (reference)', function t() { // eslint-disable-line max-len
	const tc = n_zero_nrhs2;
	const FERR = new Float64Array( [ -7, -7 ] );
	const BERR = new Float64Array( [ -7, -7 ] );
	const rcond = new Float64Array( [ -7 ] );
	const RWORK = new Float64Array( [ -7 ] );
	const equed = [ 'none' ];
	const info = zgbsvx( 'not-factored', 'no-transpose', 0, 0, 0, 2, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, equed, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Complex128Array( 2 ), 1, 1, 0, new Complex128Array( 2 ), 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 2 ), 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], 'none' );
	assert.equal( rcond[ 0 ], tc.rcond );
	assert.equal( RWORK[ 0 ], tc.rpvgrw );
	assert.deepEqual( toArray( FERR ), tc.ferr );
	assert.deepEqual( toArray( BERR ), tc.berr );
});
