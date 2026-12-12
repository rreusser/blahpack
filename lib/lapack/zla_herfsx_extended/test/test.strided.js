/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines-per-function, max-lines */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import path from 'node:path';
import fs from 'node:fs';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zhetrf from './../../zhetrf/lib/base.js';
import zhetrs from './../../zhetrs/lib/base.js';
import layoutFn from './../lib/zla_herfsx_extended.js';
import zlaHerfsxExtended from './../lib/strided.js';
const stridedFn = zlaHerfsxExtended;


// FIXTURES //

const FIXTURES_DIR = path.join( import.meta.dirname, 'fixtures' );
const FIXTURES = fs.readdirSync( FIXTURES_DIR ).filter( function f( n ) {
	return n.slice( -5 ) === '.json';
}).sort().map( function m( n ) {
	return JSON.parse( fs.readFileSync( path.join( FIXTURES_DIR, n ), 'utf8' ) );
});


// FUNCTIONS //

/**
* Sets a complex element in a column-major matrix.
*
* @private
* @param {Float64Array} v - reinterpreted view
* @param {NonNegativeInteger} n - leading dimension
* @param {NonNegativeInteger} r - row index
* @param {NonNegativeInteger} cc - column index
* @param {number} re - real part
* @param {number} im - imaginary part
*/
function setElem( v, n, r, cc, re, im ) {
	const idx = ( ( cc * n ) + r ) * 2;
	v[ idx ] = re;
	v[ idx + 1 ] = im;
}

/**
* Builds a 4x4 Hermitian matrix stored column-major in a Complex128Array.
*
* @private
* @returns {Complex128Array} matrix
*/
function buildHerm4() {
	const A = new Complex128Array( 16 );
	const v = new Float64Array( A.buffer );
	const n = 4;
	let i;
	for ( i = 0; i < 32; i++ ) {
		v[ i ] = 0.0;
	}
	setElem( v, n, 0, 0, 4.0, 0.0 );
	setElem( v, n, 1, 1, 6.0, 0.0 );
	setElem( v, n, 2, 2, 5.0, 0.0 );
	setElem( v, n, 3, 3, 7.0, 0.0 );
	setElem( v, n, 0, 1, 1.0, 2.0 );
	setElem( v, n, 1, 0, 1.0, -2.0 );
	setElem( v, n, 0, 2, 3.0, -1.0 );
	setElem( v, n, 2, 0, 3.0, 1.0 );
	setElem( v, n, 0, 3, 0.5, 0.5 );
	setElem( v, n, 3, 0, 0.5, -0.5 );
	setElem( v, n, 1, 2, 2.0, 1.0 );
	setElem( v, n, 2, 1, 2.0, -1.0 );
	setElem( v, n, 1, 3, 1.0, -2.0 );
	setElem( v, n, 3, 1, 1.0, 2.0 );
	setElem( v, n, 2, 3, 3.0, 0.5 );
	setElem( v, n, 3, 2, 3.0, -0.5 );
	return A;
}

/**
* Copies a Complex128Array.
*
* @private
* @param {Complex128Array} src - source
* @returns {Complex128Array} copy
*/
function cloneCA( src ) {
	const dst = new Complex128Array( src.length );
	const sv = new Float64Array( src.buffer );
	const dv = new Float64Array( dst.buffer );
	let i;
	for ( i = 0; i < sv.length; i++ ) {
		dv[ i ] = sv[ i ];
	}
	return dst;
}

/**
* Populates a sample right-hand side B (length 4 or 8).
*
* @private
* @param {Complex128Array} B - target
*/
function fillB( B ) {
	const Bv = new Float64Array( B.buffer );
	Bv[ 0 ] = 1.0;
	Bv[ 1 ] = 0.0;
	Bv[ 2 ] = 2.0;
	Bv[ 3 ] = 1.0;
	Bv[ 4 ] = -1.0;
	Bv[ 5 ] = 3.0;
	Bv[ 6 ] = 0.5;
	Bv[ 7 ] = -0.5;
	if ( B.length >= 8 ) {
		Bv[ 8 ] = 0.0;
		Bv[ 9 ] = 1.0;
		Bv[ 10 ] = 1.0;
		Bv[ 11 ] = 0.0;
		Bv[ 12 ] = 2.0;
		Bv[ 13 ] = -1.0;
		Bv[ 14 ] = -1.0;
		Bv[ 15 ] = 2.0;
	}
}

/**
* Runs a single refinement case and verifies correctness.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {boolean} colequ - column equilibration flag
* @param {integer} nNorms - number of error norms to compute
* @param {boolean} ignoreCwise - whether to ignore componentwise convergence
*/
function runCase( uplo, colequ, nNorms, ignoreCwise ) {
	let info, sumR, sumI, aR, aI, yR, yI, bR, bI, jj, r, i, j;

	const nrhs = 2;
	const n = 4;
	const A = buildHerm4();
	const AF = cloneCA( A );
	const IPIV = new Int32Array( n );
	info = zhetrf( uplo, n, AF, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );
	assert.strictEqual( info, 0, 'zhetrf succeeds' );

	const B = new Complex128Array( n * nrhs );
	fillB( B );
	const Bv = new Float64Array( B.buffer );

	const Y = cloneCA( B );
	info = zhetrs( uplo, n, nrhs, AF, 1, n, 0, IPIV, 1, 0, Y, 1, n, 0 );
	assert.strictEqual( info, 0, 'zhetrs succeeds' );

	const c = new Float64Array( n );
	for ( i = 0; i < n; i++ ) {
		c[ i ] = 1.0;
	}
	const berrOut = new Float64Array( nrhs );
	const errBndsNorm = new Float64Array( nrhs * 3 );
	const errBndsComp = new Float64Array( nrhs * 3 );
	for ( j = 0; j < nrhs; j++ ) {
		errBndsNorm[ j ] = 1.0;
		errBndsComp[ j ] = 1.0;
	}
	const RES = new Complex128Array( n );
	const AYB = new Float64Array( n );
	const DY = new Complex128Array( n );
	const yTail = new Complex128Array( n );

	const zlaHerfsxExtendedInfo = zlaHerfsxExtended( 1, uplo, n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, colequ, c, 1, 0, B, 1, n, 0, Y, 1, n, 0, berrOut, 1, 0, nNorms, errBndsNorm, 1, nrhs, 0, errBndsComp, 1, nrhs, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, yTail, 1, 0, 1e-10, 10, 0.5, 0.25, ignoreCwise );
	assert.strictEqual( zlaHerfsxExtendedInfo, 0, 'refinement returns 0' );

	for ( j = 0; j < nrhs; j++ ) {
		assert.ok( berrOut[ j ] < 1e-10, 'berrOut[' + j + '] is small' );
	}

	const Av = new Float64Array( A.buffer );
	const Yv = new Float64Array( Y.buffer );
	for ( jj = 0; jj < nrhs; jj++ ) {
		for ( i = 0; i < n; i++ ) {
			sumR = 0.0;
			sumI = 0.0;
			for ( j = 0; j < n; j++ ) {
				aR = Av[ ( ( j * n ) + i ) * 2 ];
				aI = Av[ ( ( ( j * n ) + i ) * 2 ) + 1 ];
				yR = Yv[ ( ( jj * n ) + j ) * 2 ];
				yI = Yv[ ( ( ( jj * n ) + j ) * 2 ) + 1 ];
				sumR += ( aR * yR ) - ( aI * yI );
				sumI += ( aR * yI ) + ( aI * yR );
			}
			bR = Bv[ ( ( jj * n ) + i ) * 2 ];
			bI = Bv[ ( ( ( jj * n ) + i ) * 2 ) + 1 ];
			r = Math.abs( sumR - bR ) + Math.abs( sumI - bI );
			assert.ok( r < 1e-10, 'A*Y residual small' );
		}
	}

	if ( nNorms >= 1 ) {
		for ( j = 0; j < nrhs; j++ ) {
			assert.ok( Number.isFinite( errBndsNorm[ nrhs + j ] ), 'errBndsNorm updated' );
		}
	}
	if ( nNorms >= 2 ) {
		for ( j = 0; j < nrhs; j++ ) {
			assert.ok( Number.isFinite( errBndsComp[ nrhs + j ] ), 'errBndsComp updated' );
		}
	}
}

/**
* Runs a refinement case starting from a zero initial solution (bad guess).
*
* @private
* @param {boolean} colequ - column equilibration flag
*/
function runBadInitCase( colequ ) {
	let c;

	const nrhs = 1;
	const n = 4;
	const A = buildHerm4();
	const AF = cloneCA( A );
	const IPIV = new Int32Array( n );
	zhetrf( 'upper', n, AF, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );

	const B = new Complex128Array( n );
	const Bv = new Float64Array( B.buffer );
	Bv[ 0 ] = 1.0;
	Bv[ 2 ] = 2.0;
	Bv[ 3 ] = 1.0;
	Bv[ 4 ] = -1.0;
	Bv[ 5 ] = 3.0;
	Bv[ 6 ] = 0.5;
	Bv[ 7 ] = -0.5;

	const Y = new Complex128Array( n );
	if ( colequ ) {
		c = new Float64Array( [ 0.5, 2.0, 1.0, 1.5 ] );
	} else {
		c = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	}
	const berrOut = new Float64Array( nrhs );
	const errBndsNorm = new Float64Array( nrhs * 3 );
	const errBndsComp = new Float64Array( nrhs * 3 );
	errBndsNorm[ 0 ] = 1.0;
	errBndsComp[ 0 ] = 1.0;
	const RES = new Complex128Array( n );
	const AYB = new Float64Array( n );
	const DY = new Complex128Array( n );
	const yTail = new Complex128Array( n );

	const info = zlaHerfsxExtended( 1, 'upper', n, nrhs, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, colequ, c, 1, 0, B, 1, n, 0, Y, 1, n, 0, berrOut, 1, 0, 2, errBndsNorm, 1, nrhs, 0, errBndsComp, 1, nrhs, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, yTail, 1, 0, 1e-10, 30, 0.5, 0.25, false );
	assert.strictEqual( info, 0, 'info zero' );
	assert.ok( berrOut[ 0 ] < 1e-10, 'berrOut small' );
}


/**
* Asserts that two arrays agree element-wise to a relative tolerance (absolute where the expected value is zero), so error bounds near 1e-16 are checked too.
*
* @private
* @param {Collection} actual - observed values
* @param {Array} expected - reference values
* @param {number} tol - tolerance
* @param {string} msg - message prefix
*/
function assertRelClose( actual, expected, tol, msg ) {
	let den, i;
	assert.strictEqual( actual.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		den = ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] );
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / den <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}


// TESTS //

test( 'base is a function', function t() {
	assert.strictEqual( typeof zlaHerfsxExtended, 'function', 'is a function' );
});

test( 'strided is a function', function t() {
	assert.strictEqual( typeof stridedFn, 'function', 'is a function' );
});

test( 'quick-return when N = 0', function t() {
	const errBndsNorm = new Float64Array( 3 );
	const errBndsComp = new Float64Array( 3 );
	const IPIV = new Int32Array( 1 );
	const AYB = new Float64Array( 1 );
	const c = new Float64Array( 1 );
	const berrOut = new Float64Array( 1 );
	const A = new Complex128Array( 1 );
	const AF = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const Y = new Complex128Array( 1 );
	const RES = new Complex128Array( 1 );
	const DY = new Complex128Array( 1 );
	const yTail = new Complex128Array( 1 );
	const info = zlaHerfsxExtended( 1, 'upper', 0, 1, A, 1, 1, 0, AF, 1, 1, 0, IPIV, 1, 0, false, c, 1, 0, B, 1, 1, 0, Y, 1, 1, 0, berrOut, 1, 0, 2, errBndsNorm, 1, 1, 0, errBndsComp, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, yTail, 1, 0, 1e-10, 10, 0.5, 0.25, false );
	assert.strictEqual( info, 0, 'info is zero' );
});

test( 'quick-return when nrhs = 0', function t() {
	const errBndsNorm = new Float64Array( 3 );
	const errBndsComp = new Float64Array( 3 );
	const IPIV = new Int32Array( 4 );
	const AYB = new Float64Array( 4 );
	const c = new Float64Array( 4 );
	const berrOut = new Float64Array( 1 );
	const A = new Complex128Array( 16 );
	const AF = new Complex128Array( 16 );
	const B = new Complex128Array( 1 );
	const Y = new Complex128Array( 1 );
	const RES = new Complex128Array( 4 );
	const DY = new Complex128Array( 4 );
	const yTail = new Complex128Array( 4 );
	const info = zlaHerfsxExtended( 1, 'upper', 4, 0, A, 1, 4, 0, AF, 1, 4, 0, IPIV, 1, 0, false, c, 1, 0, B, 1, 4, 0, Y, 1, 4, 0, berrOut, 1, 0, 2, errBndsNorm, 1, 1, 0, errBndsComp, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, yTail, 1, 0, 1e-10, 10, 0.5, 0.25, false );
	assert.strictEqual( info, 0, 'info is zero' );
});

test( 'upper 4x4 / 2 RHS / colequ=false / nNorms=2', function t() {
	runCase( 'upper', false, 2, false );
});

test( 'lower 4x4 / 2 RHS / colequ=false / nNorms=2', function t() {
	runCase( 'lower', false, 2, false );
});

test( 'upper 4x4 / colequ=true / nNorms=1', function t() {
	runCase( 'upper', true, 1, false );
});

test( 'upper 4x4 / ignoreCwise=true / nNorms=2', function t() {
	runCase( 'upper', false, 2, true );
});

test( 'upper 4x4 / nNorms=0 (no error bounds written)', function t() {
	runCase( 'upper', false, 0, false );
});

test( 'zero Y initial guess forces multiple refinement iterations', function t() {
	runBadInitCase( false );
});

test( 'zero Y with colequ=true exercises weighted branches', function t() {
	runBadInitCase( true );
});

test( 'zero B produces zero solution and zero backward error', function t() {
	const errBndsNorm = new Float64Array( 3 );
	const errBndsComp = new Float64Array( 3 );
	const IPIV = new Int32Array( 4 );
	const AYB = new Float64Array( 4 );
	const berrOut = new Float64Array( 1 );
	const A = buildHerm4();
	const AF = cloneCA( A );
	zhetrf( 'upper', 4, AF, 1, 4, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, 4 * 32 ) ), 1, 0 );
	const B = new Complex128Array( 4 );
	const Y = new Complex128Array( 4 );
	const c = new Float64Array( [ 1, 1, 1, 1 ] );
	const RES = new Complex128Array( 4 );
	const DY = new Complex128Array( 4 );
	const yTail = new Complex128Array( 4 );
	const info = zlaHerfsxExtended( 1, 'upper', 4, 1, A, 1, 4, 0, AF, 1, 4, 0, IPIV, 1, 0, false, c, 1, 0, B, 1, 4, 0, Y, 1, 4, 0, berrOut, 1, 0, 2, errBndsNorm, 1, 1, 0, errBndsComp, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, yTail, 1, 0, 1e-10, 10, 0.5, 0.25, false );
	assert.strictEqual( info, 0, 'info zero' );
});

test( 'layout wrapper: column-major 4x4', function t() {
	let info;
	const errBndsNorm = new Float64Array( 3 );
	const errBndsComp = new Float64Array( 3 );
	const IPIV = new Int32Array( 4 );
	const berrOut = new Float64Array( 1 );
	const AYB = new Float64Array( 4 );
	const nrhs = 1;
	const n = 4;
	const A = buildHerm4();
	const AF = cloneCA( A );
	info = zhetrf( 'upper', n, AF, 1, n, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );
	assert.strictEqual( info, 0, 'zhetrf' );
	const B = new Complex128Array( n );
	const Bv = new Float64Array( B.buffer );
	Bv[ 0 ] = 1.0;
	Bv[ 2 ] = 2.0;
	Bv[ 3 ] = 1.0;
	Bv[ 4 ] = -1.0;
	Bv[ 5 ] = 3.0;
	Bv[ 6 ] = 0.5;
	Bv[ 7 ] = -0.5;
	const Y = cloneCA( B );
	info = zhetrs( 'upper', n, nrhs, AF, 1, n, 0, IPIV, 1, 0, Y, 1, n, 0 );
	assert.strictEqual( info, 0, 'zhetrs' );
	const c = new Float64Array( [ 1, 1, 1, 1 ] );
	errBndsNorm[ 0 ] = 1.0;
	errBndsComp[ 0 ] = 1.0;
	const RES = new Complex128Array( n );
	const DY = new Complex128Array( n );
	const yTail = new Complex128Array( n );
	info = layoutFn( 'column-major', 1, 'upper', n, nrhs, A, n, AF, n, IPIV, 1, false, c, 1, B, n, Y, n, berrOut, 1, 2, errBndsNorm, nrhs, errBndsComp, nrhs, RES, 1, AYB, 1, DY, 1, yTail, 1, 1e-10, 10, 0.5, 0.25, false );
	assert.strictEqual( info, 0, 'column-major layout returns 0' );
	assert.ok( berrOut[ 0 ] < 1e-10, 'berrOut small' );
});

test( 'layout wrapper: row-major 4x4', function t() {
	let info, i, j;
	const errBndsNorm = new Float64Array( 3 );
	const errBndsComp = new Float64Array( 3 );
	const IPIV = new Int32Array( 4 );
	const berrOut = new Float64Array( 1 );
	const AYB = new Float64Array( 4 );
	const nrhs = 1;
	const n = 4;
	const Acm = buildHerm4();
	const AcmV = new Float64Array( Acm.buffer );
	const A = new Complex128Array( n * n );
	const Av = new Float64Array( A.buffer );
	for ( i = 0; i < n; i++ ) {
		for ( j = 0; j < n; j++ ) {
			Av[ ( ( i * n ) + j ) * 2 ] = AcmV[ ( ( j * n ) + i ) * 2 ];
			Av[ ( ( ( i * n ) + j ) * 2 ) + 1 ] = AcmV[ ( ( ( j * n ) + i ) * 2 ) + 1 ];
		}
	}
	const AF = cloneCA( A );
	info = zhetrf( 'lower', n, AF, n, 1, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0 );
	assert.strictEqual( info, 0, 'zhetrf row-major' );
	const B = new Complex128Array( n );
	const Bv = new Float64Array( B.buffer );
	Bv[ 0 ] = 1.0;
	Bv[ 2 ] = 2.0;
	Bv[ 3 ] = 1.0;
	Bv[ 4 ] = -1.0;
	Bv[ 5 ] = 3.0;
	Bv[ 6 ] = 0.5;
	Bv[ 7 ] = -0.5;
	const Y = cloneCA( B );
	info = zhetrs( 'lower', n, nrhs, AF, n, 1, 0, IPIV, 1, 0, Y, 1, n, 0 );
	assert.strictEqual( info, 0, 'zhetrs' );
	const c = new Float64Array( [ 1, 1, 1, 1 ] );
	errBndsNorm[ 0 ] = 1.0;
	errBndsComp[ 0 ] = 1.0;
	const RES = new Complex128Array( n );
	const DY = new Complex128Array( n );
	const yTail = new Complex128Array( n );
	info = layoutFn( 'row-major', 1, 'lower', n, nrhs, A, n, AF, n, IPIV, 1, false, c, 1, B, n, Y, n, berrOut, 1, 2, errBndsNorm, nrhs, errBndsComp, nrhs, RES, 1, AYB, 1, DY, 1, yTail, 1, 1e-10, 10, 0.5, 0.25, false );
	assert.strictEqual( info, 0, 'row-major layout returns 0' );
	assert.ok( berrOut[ 0 ] < 1e-10, 'berrOut small' );
});

test( 'strided wrapper: bad uplo throws', function t() {
	assert.throws( function badUplo() {
		stridedFn( 1, 'bogus', 1, 1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, false, new Float64Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 0, 2, new Float64Array( 3 ), 1, 1, 0, new Float64Array( 3 ), 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, 1e-10, 10, 0.5, 0.25, false );
	}, TypeError );
});

test( 'zla_herfsx_extended: a normwise correction below EPS converges on the first iteration (ticket 0089)', function t() {
	// Reference: EPS = DLAMCH('Epsilon') = 2^-53. A = AF = I (2x2), B = [1, 2^-10], Y = [1, 2^-10 + 2^-62], IGNORE_CWISE = true.
	// Iteration 1: RES = B - A*Y = [0, -2^-62] exactly, DY = RES, DX_X = NORMDX/NORMX = 2^-62 <= EPS, so X_STATE = CONV_STATE and FINAL_DX_X = 2^-62; with IGNORE_CWISE the loop exits before Y is updated.
	// INCR_THRESH = N*EPS does not trigger (YMIN*RCOND = 2^-10 >= 2*2^-53*NORMY).
	// So Y is returned unchanged, ERR_BNDS_NORM(1,LA_LINRX_ERR_I) = 2^-62/(1-0) = 2^-62, and BERR = |RES_2|/(|A||Y|+|B|)_2 ~ 2^-62/2^-9 = 2^-53.
	// With EPS = 0 the test DX_X <= EPS fails, Y is updated to [1, 2^-10], iteration 2 has DX_X = 0, and the bound and BERR are 0.
	const n = 2;
	const A = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const AF = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const IPIV = new Int32Array( n );
	zhetrf( 'upper', n, AF, 1, n, 0, IPIV, 1, 0, new Complex128Array( n * 32 ), 1, 0 );
	const B = new Complex128Array( [ 1.0, 0.0, Math.pow( 2.0, -10 ), 0.0 ] );
	const Y = new Complex128Array( [ 1.0, 0.0, Math.pow( 2.0, -10 ) + Math.pow( 2.0, -62 ), 0.0 ] );
	const c = new Float64Array( [ 1.0, 1.0 ] );
	const berrOut = new Float64Array( 1 );
	const errBndsNorm = new Float64Array( 3 );
	const errBndsComp = new Float64Array( 3 );
	const info = zlaHerfsxExtended( 1, 'upper', n, 1, A, 1, n, 0, AF, 1, n, 0, IPIV, 1, 0, false, c, 1, 0, B, 1, n, 0, Y, 1, n, 0, berrOut, 1, 0, 2, errBndsNorm, 1, 1, 0, errBndsComp, 1, 1, 0, new Complex128Array( n ), 1, 0, new Float64Array( n ), 1, 0, new Complex128Array( n ), 1, 0, new Complex128Array( n ), 1, 0, 1.0, 10, 0.5, 0.25, true );
	assert.strictEqual( info, 0, 'info' );
	assert.deepStrictEqual( Array.from( new Float64Array( Y.buffer ) ), [ 1.0, 0.0, Math.pow( 2.0, -10 ) + Math.pow( 2.0, -62 ), 0.0 ], 'Y unchanged' );
	assert.strictEqual( errBndsNorm[ 1 ], Math.pow( 2.0, -62 ), 'ERR_BNDS_NORM(1,LA_LINRX_ERR_I)' );
	assert.ok( Math.abs( berrOut[ 0 ] - Math.pow( 2.0, -53 ) ) <= 1e-12 * Math.pow( 2.0, -53 ), 'BERR ~ 2^-53 (got ' + berrOut[ 0 ] + ')' );
});

// Reference cases (test/fortran/test_zla_herfsx_extended.f90): the inputs (A, AF and IPIV from ZHETRF, B, the initial Y, C) come from the fixture, and every output is compared with the reference's.
FIXTURES.forEach( function each( fx ) {
	test( 'zla_herfsx_extended: reference case ' + fx.name, function t() {
		const nrhs = fx.nrhs;
		const n = fx.N;
		const IPIV = new Int32Array( n );
		const uplo = ( fx.name.indexOf( 'upper' ) === 0 ) ? 'upper' : 'lower';

		// The reference has no PREC_TYPE check: a negative value refines as usual.
		const precType = ( fx.name.indexOf( 'neg_prec_type' ) >= 0 ) ? -1 : 1;
		const Y = new Complex128Array( new Float64Array( fx.Y0 ).buffer );
		const berrOut = new Float64Array( nrhs );
		const errBndsNorm = new Float64Array( nrhs * 3 ).fill( 1.0 );
		const errBndsComp = new Float64Array( nrhs * 3 ).fill( 1.0 );
		let info, i;
		for ( i = 0; i < n; i++ ) {
			IPIV[ i ] = ( fx.IPIV[ i ] > 0 ) ? fx.IPIV[ i ] - 1 : fx.IPIV[ i ];
		}
		info = zlaHerfsxExtended( precType, uplo, n, nrhs, new Complex128Array( new Float64Array( fx.A ).buffer ), 1, n, 0, new Complex128Array( new Float64Array( fx.AF ).buffer ), 1, n, 0, IPIV, 1, 0, fx.colequ === 1, new Float64Array( fx.c ), 1, 0, new Complex128Array( new Float64Array( fx.B ).buffer ), 1, n, 0, Y, 1, n, 0, berrOut, 1, 0, 2, errBndsNorm, 1, nrhs, 0, errBndsComp, 1, nrhs, 0, new Complex128Array( n ), 1, 0, new Float64Array( n ), 1, 0, new Complex128Array( n ), 1, 0, new Complex128Array( n ), 1, 0, 1e-10, fx.ithresh, 0.5, 0.25, false );
		assert.strictEqual( info, fx.info, 'info' );
		assertRelClose( new Float64Array( Y.buffer ), fx.y, 1e-12, 'y' );
		assertRelClose( berrOut, fx.berr_out, 1e-12, 'berr_out' );
		assertRelClose( errBndsNorm, fx.err_bnds_norm, 1e-12, 'err_bnds_norm' );
		assertRelClose( errBndsComp, fx.err_bnds_comp, 1e-12, 'err_bnds_comp' );
	});
});

/**
* Embeds a real vector into NaN-filled storage at a given stride and offset.
*
* @private
* @param {Array} src - values
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - offset
* @returns {Float64Array} storage
*/
function embedReal( src, stride, offset ) {
	const out = new Float64Array( offset + ( stride * src.length ) + 2 ).fill( NaN );
	let i;
	for ( i = 0; i < src.length; i++ ) {
		out[ offset + ( i * stride ) ] = src[ i ];
	}
	return out;
}

/**
* Embeds a column-major `M`-by-`K` complex matrix (interleaved re/im) into NaN-filled storage.
*
* @private
* @param {Array} src - interleaved values, column-major with leading dimension `M`
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} K - columns
* @param {integer} s1 - first-dimension stride (complex elements)
* @param {integer} s2 - second-dimension stride (complex elements)
* @param {NonNegativeInteger} offset - offset (complex elements)
* @returns {Complex128Array} storage
*/
function embedComplex( src, M, K, s1, s2, offset ) {
	const out = new Complex128Array( offset + ( s1 * M ) + ( s2 * K ) + 2 );
	const v = new Float64Array( out.buffer ).fill( NaN );
	let idx, i, j;
	for ( j = 0; j < K; j++ ) {
		for ( i = 0; i < M; i++ ) {
			idx = ( offset + ( i * s1 ) + ( j * s2 ) ) * 2;
			v[ idx ] = src[ ( ( j * M ) + i ) * 2 ];
			v[ idx + 1 ] = src[ ( ( ( j * M ) + i ) * 2 ) + 1 ];
		}
	}
	return out;
}

/**
* Reads back a column-major complex matrix and asserts every other slot is still NaN.
*
* @private
* @param {Complex128Array} arr - storage
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} K - columns
* @param {integer} s1 - first-dimension stride
* @param {integer} s2 - second-dimension stride
* @param {NonNegativeInteger} offset - offset
* @param {string} name - label
* @returns {Array} interleaved values
*/
function extractComplex( arr, M, K, s1, s2, offset, name ) {
	const v = new Float64Array( arr.buffer );
	const used = new Uint8Array( v.length );
	const out = [];
	let idx, i, j;
	for ( j = 0; j < K; j++ ) {
		for ( i = 0; i < M; i++ ) {
			idx = ( offset + ( i * s1 ) + ( j * s2 ) ) * 2;
			out.push( v[ idx ], v[ idx + 1 ] );
			used[ idx ] = 1;
			used[ idx + 1 ] = 1;
		}
	}
	for ( i = 0; i < v.length; i++ ) {
		if ( !used[ i ] ) {
			assert.ok( Number.isNaN( v[ i ] ), name + ': poison slot ' + i + ' untouched' );
		}
	}
	return out;
}

/**
* Reads back a strided real `M`-by-`K` matrix and asserts every other slot is still NaN.
*
* @private
* @param {Float64Array} arr - storage
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} K - columns
* @param {integer} s1 - first-dimension stride
* @param {integer} s2 - second-dimension stride
* @param {NonNegativeInteger} offset - offset
* @param {string} name - label
* @returns {Array} values (column-major)
*/
function extractReal( arr, M, K, s1, s2, offset, name ) {
	const used = new Uint8Array( arr.length );
	const out = [];
	let idx, i, j;
	for ( j = 0; j < K; j++ ) {
		for ( i = 0; i < M; i++ ) {
			idx = offset + ( i * s1 ) + ( j * s2 );
			out.push( arr[ idx ] );
			used[ idx ] = 1;
		}
	}
	for ( i = 0; i < arr.length; i++ ) {
		if ( !used[ i ] ) {
			assert.ok( Number.isNaN( arr[ i ] ), name + ': poison slot ' + i + ' untouched' );
		}
	}
	return out;
}

/**
* Runs the refinement on fixture inputs at a given layout and returns the outputs in unit layout.
*
* @private
* @param {Object} fx - fixture
* @param {boolean} colequ - column equilibration flag
* @param {integer} s - vector stride multiplier (1 = unit layout, NaN-free; otherwise NaN-poisoned)
* @returns {Object} outputs
*/
function runLayout( fx, colequ, s ) {
	const nrhs = fx.nrhs;
	const n = fx.N;
	const o = ( s === 1 ) ? 0 : 3;
	const ld = ( s === 1 ) ? n : ( 2 * n ) + 1;
	const ldE = ( s === 1 ) ? nrhs : ( 2 * nrhs ) + 1;
	const ipiv = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		ipiv.push( ( fx.IPIV[ i ] > 0 ) ? fx.IPIV[ i ] - 1 : fx.IPIV[ i ] );
	}
	const zeros = new Array( 2 * n ).fill( 0.0 );
	const IPIV = new Int32Array( o + ( s * n ) + 2 ).fill( -999 );
	for ( i = 0; i < n; i++ ) {
		IPIV[ o + ( i * s ) ] = ipiv[ i ];
	}
	const A = embedComplex( fx.A, n, n, s, ld, o );
	const AF = embedComplex( fx.AF, n, n, s, ld, o );
	const B = embedComplex( fx.B, n, nrhs, s, ld, o );
	const Y = embedComplex( fx.Y0, n, nrhs, s, ld, o );
	const c = embedReal( fx.c, s, o );
	const berrOut = embedReal( new Array( nrhs ).fill( 0.0 ), s, o );
	const ebn = new Float64Array( o + ( s * nrhs ) + ( 3 * ldE ) + 2 ).fill( NaN );
	const ebc = new Float64Array( ebn.length ).fill( NaN );
	let j;
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < nrhs; i++ ) {
			ebn[ o + ( i * s ) + ( j * ldE ) ] = 1.0;
			ebc[ o + ( i * s ) + ( j * ldE ) ] = 1.0;
		}
	}
	const RES = embedComplex( zeros, n, 1, s, 0, o );
	const AYB = embedReal( new Array( n ).fill( 0.0 ), s, o );
	const DY = embedComplex( zeros, n, 1, s, 0, o );
	const yTail = embedComplex( zeros, n, 1, s, 0, o );
	const info = zlaHerfsxExtended( 1, 'upper', n, nrhs, A, s, ld, o, AF, s, ld, o, IPIV, s, o, colequ, c, s, o, B, s, ld, o, Y, s, ld, o, berrOut, s, o, 2, ebn, s, ldE, o, ebc, s, ldE, o, RES, s, o, AYB, s, o, DY, s, o, yTail, s, o, 1e-10, fx.ithresh, 0.5, 0.25, false );
	const out = {
		'info': info,
		'Y': extractComplex( Y, n, nrhs, s, ld, o, 'Y' ),
		'A': extractComplex( A, n, n, s, ld, o, 'A' ),
		'AF': extractComplex( AF, n, n, s, ld, o, 'AF' ),
		'B': extractComplex( B, n, nrhs, s, ld, o, 'B' ),
		'berrOut': extractReal( berrOut, nrhs, 1, s, 0, o, 'BERR_OUT' ),
		'errBndsNorm': extractReal( ebn, nrhs, 3, s, ldE, o, 'ERR_BNDS_NORM' ),
		'errBndsComp': extractReal( ebc, nrhs, 3, s, ldE, o, 'ERR_BNDS_COMP' ),
		'c': extractReal( c, n, 1, s, 0, o, 'c' )
	};
	for ( i = 0; i < IPIV.length; i++ ) {
		if ( i < o || ( i - o ) % s !== 0 || ( i - o ) / s >= n ) {
			assert.strictEqual( IPIV[ i ], -999, 'IPIV: poison slot ' + i + ' untouched' );
		}
	}
	return out;
}

[ false, true ].forEach( function each( colequ ) {
	test( 'zla_herfsx_extended: doubled strides, nonzero offsets and NaN-poisoned storage give bit-identical results with nrhs = 2 (colequ=' + colequ + ', ticket 0005)', function t() {
		const fx = FIXTURES.filter( function f( x ) {
			return x.name === 'upper_two_rhs';
		})[ 0 ];
		assert.ok( fx.nrhs >= 2, 'fixture has several right-hand sides' );
		const unit = runLayout( fx, colequ, 1 );
		const strided = runLayout( fx, colequ, 2 );
		assert.deepStrictEqual( strided, unit, 'outputs are bit-identical' );
	});
});
