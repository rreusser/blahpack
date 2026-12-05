/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zsyconvf from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zsyconvf, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zsyconvf.strided, 'function', 'has strided method' ); // eslint-disable-line max-len
});

test( 'main export returns 0 on quick-return for N=0', function t() {

	const A = new Complex128Array( 0 );
	const E = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const info = zsyconvf( 'column-major', 'upper', 'convert', 0, A, 1, E, 1, IPIV, 1 ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns 0' );
});

test( 'strided method returns 0 on quick-return for N=0', function t() {

	const A = new Complex128Array( 0 );
	const E = new Complex128Array( 0 );
	const IPIV = new Int32Array( 0 );
	const info = zsyconvf.strided( 'upper', 'convert', 0, A, 1, 1, 0, E, 1, 0, IPIV, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns 0' );
});

test( 'main export accepts lower uplo and revert way', function t() {

	const A = new Complex128Array( 4 );
	const E = new Complex128Array( 2 );
	const IPIV = new Int32Array( [ 0, 1 ] );
	const info = zsyconvf( 'column-major', 'lower', 'revert', 2, A, 2, E, 1, IPIV, 1 ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns 0' );
});
