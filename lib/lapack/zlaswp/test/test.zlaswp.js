/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaswp from './../lib/zlaswp.js';


// FUNCTIONS //

/**
* Returns a column of complex values `v + (v/10)i` for each `v`, so that a swap of real parts without the imaginary parts would show.
*/
function column( values ) {
	const out = [];
	let i;
	for ( i = 0; i < values.length; i++ ) {
		out.push( values[ i ], values[ i ] / 10 );
	}
	return new Complex128Array( out );
}

/**
* Returns the real parts of a complex array, after checking that each imaginary part still belongs to its real part.
*/
function realParts( A ) {
	const v = reinterpret( A, 0 );
	const out = [];
	let i;
	for ( i = 0; i < v.length; i += 2 ) {
		assert.strictEqual( v[ i + 1 ], v[ i ] / 10, 'imaginary part moved with its real part' );
		out.push( v[ i ] );
	}
	return out;
}


// TESTS //

test( 'zlaswp is a function', function t() {
	assert.strictEqual( typeof zlaswp, 'function', 'is a function' );
});

test( 'zlaswp has expected arity', function t() {
	assert.strictEqual( zlaswp.length, 9, 'has expected arity' );
});

test( 'zlaswp throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zlaswp( 'invalid', 2, new Complex128Array( 4 ), 2, 0, 1, 1, new Int32Array( 2 ), 1 );
	}, TypeError );
});

test( 'zlaswp throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlaswp( 'row-major', -1, new Complex128Array( 4 ), 2, 0, 1, 1, new Int32Array( 2 ), 1 );
	}, RangeError );
});

test( 'zlaswp applies pivots in order when inck is nonnegative', function t() {
	let out = zlaswp( 'column-major', 1, column( [ 10, 20, 30 ] ), 3, 0, 2, 1, new Int32Array( [ 1, 2, 2 ] ), 1 );
	assert.deepStrictEqual( realParts( out ), [ 20, 30, 10 ] );

	// inck = 0 applies the pivots in order, as dlaswp does:
	out = zlaswp( 'column-major', 1, column( [ 10, 20, 30 ] ), 3, 0, 2, 0, new Int32Array( [ 1, 2, 2 ] ), 1 );
	assert.deepStrictEqual( realParts( out ), [ 20, 30, 10 ] );
});

test( 'zlaswp applies pivots in reverse order when inck is negative', function t() {
	const out = zlaswp( 'column-major', 1, column( [ 10, 20, 30 ] ), 3, 0, 2, -1, new Int32Array( [ 1, 2, 2 ] ), 1 );
	assert.deepStrictEqual( realParts( out ), [ 30, 10, 20 ] );
});

test( 'zlaswp supports non-unit and negative IPIV strides', function t() {
	let out = zlaswp( 'column-major', 1, column( [ 10, 20, 30 ] ), 3, 0, 2, 1, new Int32Array( [ 1, 99, 2, 99, 2 ] ), 2 );
	assert.deepStrictEqual( realParts( out ), [ 20, 30, 10 ] );

	out = zlaswp( 'column-major', 1, column( [ 10, 20, 30 ] ), 3, 0, 2, 1, new Int32Array( [ 2, 2, 1 ] ), -1 );
	assert.deepStrictEqual( realParts( out ), [ 20, 30, 10 ] );

	out = zlaswp( 'column-major', 1, column( [ 10, 20, 30 ] ), 3, 0, 2, -1, new Int32Array( [ 2, 2, 1 ] ), -1 );
	assert.deepStrictEqual( realParts( out ), [ 30, 10, 20 ] );
});

test( 'zlaswp supports row-major layout', function t() {
	// 3x2 row-major matrix:
	const out = zlaswp( 'row-major', 2, column( [ 1, 2, 3, 4, 5, 6 ] ), 2, 0, 2, 1, new Int32Array( [ 1, 2, 2 ] ), 1 );
	assert.deepStrictEqual( realParts( out ), [ 3, 4, 5, 6, 1, 2 ] );
});

test( 'zlaswp gives the same result as dlaswp on the same pivots, for every argument (ticket 0038)', async function t() {
	const dlaswp = ( await import( './../../dlaswp/lib/dlaswp.js' ) ).default;
	const IPIV = new Int32Array( [ 3, 99, 2, 99, 3, 99, 3 ] );
	[ 'column-major', 'row-major' ].forEach( function eachOrder( order ) {
		[ -1, 0, 1 ].forEach( function eachInck( inck ) {
			[ -2, 2 ].forEach( function eachStride( s ) {
				const re = [ 1, 2, 3, 4, 5, 6, 7, 8 ];
				const d = dlaswp( order, 2, new Float64Array( re ), 2, 0, 3, inck, IPIV, s );
				const z = zlaswp( order, 2, column( re ), 2, 0, 3, inck, IPIV, s );
				assert.deepStrictEqual( realParts( z ), Array.from( d ), order + ' inck=' + inck + ' strideIPIV=' + s );
			});
		});
	});
});
