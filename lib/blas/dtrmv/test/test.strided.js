/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtrmv from './../lib/strided.js';
import { assertReference, fromHex, toHex } from './../../../../test/harness/exact.js';
const strided = dtrmv;

// FIXTURES //

import upper_n_nonunit from './fixtures/upper_n_nonunit.json' with { type: 'json' };
import lower_n_nonunit from './fixtures/lower_n_nonunit.json' with { type: 'json' };
import upper_t_nonunit from './fixtures/upper_t_nonunit.json' with { type: 'json' };
import lower_t_nonunit from './fixtures/lower_t_nonunit.json' with { type: 'json' };
import upper_n_unit from './fixtures/upper_n_unit.json' with { type: 'json' };
import lower_t_unit from './fixtures/lower_t_unit.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import neg_stride from './fixtures/neg_stride.json' with { type: 'json' };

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

// Upper triangular 3x3 (col-major): [2 3 4; 0 5 6; 0 0 7]
const AU = new Float64Array( [ 2, 0, 0, 3, 5, 0, 4, 6, 7 ] );

// Lower triangular 3x3 (col-major): [2 0 0; 3 5 0; 4 6 7]
const AL = new Float64Array( [ 2, 3, 4, 0, 5, 6, 0, 0, 7 ] );

// TESTS //

test( 'dtrmv: upper, no-transpose, non-unit diag', function t() {
	const tc = upper_n_nonunit;
	const x = new Float64Array( [ 1, 2, 3 ] );
	dtrmv( 'upper', 'no-transpose', 'non-unit', 3, AU, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: lower, no-transpose, non-unit diag', function t() {
	const tc = lower_n_nonunit;
	const x = new Float64Array( [ 1, 2, 3 ] );
	dtrmv( 'lower', 'no-transpose', 'non-unit', 3, AL, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: upper, transpose, non-unit diag', function t() {
	const tc = upper_t_nonunit;
	const x = new Float64Array( [ 1, 2, 3 ] );
	dtrmv( 'upper', 'transpose', 'non-unit', 3, AU, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: lower, transpose, non-unit diag', function t() {
	const tc = lower_t_nonunit;
	const x = new Float64Array( [ 1, 2, 3 ] );
	dtrmv( 'lower', 'transpose', 'non-unit', 3, AL, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: upper, no-transpose, unit diag', function t() {
	const Aunit = new Float64Array( [ 99, 0, 0, 3, 99, 0, 4, 6, 99 ] );
	const tc = upper_n_unit;
	const x = new Float64Array( [ 1, 2, 3 ] );
	dtrmv( 'upper', 'no-transpose', 'unit', 3, Aunit, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: lower, transpose, unit diag', function t() {
	const Aunit = new Float64Array( [ 99, 3, 4, 0, 99, 6, 0, 0, 99 ] );
	const tc = lower_t_unit;
	const x = new Float64Array( [ 1, 2, 3 ] );
	dtrmv( 'lower', 'transpose', 'unit', 3, Aunit, 1, 3, 0, x, 1, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: N=0 quick return', function t() {
	const x = new Float64Array( [ 99 ] );
	dtrmv( 'upper', 'no-transpose', 'non-unit', 0, new Float64Array( 0 ), 1, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( x, new Float64Array( [ 99 ] ), 1e-14, 'x' );
});

test( 'dtrmv: N=1', function t() {
	const tc = n_one;
	const x = new Float64Array( [ 3 ] );
	dtrmv( 'upper', 'no-transpose', 'non-unit', 1, new Float64Array( [ 5 ] ), 1, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: non-unit stride incx=2', function t() {
	const tc = stride;
	const x = new Float64Array( [ 1, 0, 2, 0, 3, 0 ] );
	dtrmv( 'upper', 'no-transpose', 'non-unit', 3, AU, 1, 3, 0, x, 2, 0 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

test( 'dtrmv: negative stride incx=-1', function t() {
	const tc = neg_stride;
	const x = new Float64Array( [ 1, 2, 3 ] );

	// With negative stride, start from last element
	dtrmv( 'lower', 'no-transpose', 'non-unit', 3, AL, 1, 3, 0, x, -1, 2 );
	assertArrayClose( x, tc.x, 1e-14, 'x' );
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function f() {
		strided( 'foo', 'no-transpose', 'non-unit', 3, AU, 1, 3, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function f() {
		strided( 'upper', 'foo', 'non-unit', 3, AU, 1, 3, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'foo', 3, AU, 1, 3, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', -1, AU, 1, 3, 0, x, 1, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for strideX=0', function t() {
	const x = new Float64Array( [ 1, 2, 3 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', 3, AU, 1, 3, 0, x, 0, 0 );
	}, RangeError );
});

test( 'strided: N=0 early return', function t() {

	const x = new Float64Array( [ 99 ] );
	const out = strided( 'upper', 'no-transpose', 'non-unit', 0, new Float64Array( 0 ), 1, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.equal( out, x );
	assert.equal( x[ 0 ], 99 );
});

// The blocked kernel folds `trans` into logical strides and selects a dot or
// axpy form by stride magnitude, so the four blocked regions are reached by
// varying uplo x trans x layout. N=9 exercises the four-wide main loops plus
// the scalar remainder in every region.

/**
* Computes a reference triangular matrix-vector product with plain loops.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} trans - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @param {Float64Array} x - vector
* @returns {Float64Array} result
*/
function naiveTrmv( uplo, trans, diag, N, A, sa1, sa2, x ) { // eslint-disable-line max-params
	let stored, aij, sum, i, j;
	const out = new Float64Array( N );
	for ( i = 0; i < N; i++ ) {
		sum = 0.0;
		for ( j = 0; j < N; j++ ) {
			// op(A)[i,j] = A[i,j] (no-transpose) or A[j,i] (transpose):
			if ( trans === 'no-transpose' ) {
				stored = ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
				aij = stored ? A[ ( i * sa1 ) + ( j * sa2 ) ] : 0.0;
			} else {
				stored = ( uplo === 'upper' ) ? ( j <= i ) : ( j >= i );
				aij = stored ? A[ ( j * sa1 ) + ( i * sa2 ) ] : 0.0;
			}
			if ( i === j && diag === 'unit' ) {
				aij = 1.0;
			}
			sum += aij * x[ j ];
		}
		out[ i ] = sum;
	}
	return out;
}

test( 'strided: blocked paths, N=9, all uplo x trans x diag x layout', function t() {
	let expected, layout, trans, uplo, diag, sa1, sa2, msg, A, x, i, u, v, w, d;
	const N = 9;
	const uplos = [ 'upper', 'lower' ];
	const transes = [ 'no-transpose', 'transpose' ];
	const diags = [ 'non-unit', 'unit' ];
	const layouts = [ 'col', 'row' ];

	for ( u = 0; u < uplos.length; u++ ) {
		for ( v = 0; v < transes.length; v++ ) {
			for ( d = 0; d < diags.length; d++ ) {
				for ( w = 0; w < layouts.length; w++ ) {
					uplo = uplos[ u ];
					trans = transes[ v ];
					diag = diags[ d ];
					layout = layouts[ w ];
					sa1 = ( layout === 'col' ) ? 1 : N;
					sa2 = ( layout === 'col' ) ? N : 1;

					A = new Float64Array( N * N );
					for ( i = 0; i < N * N; i++ ) {
						A[ i ] = Math.sin( i + 1.0 ) + 2.0;
					}
					x = new Float64Array( N );
					for ( i = 0; i < N; i++ ) {
						x[ i ] = Math.cos( i + 0.5 );
					}
					expected = naiveTrmv( uplo, trans, diag, N, A, sa1, sa2, x );
					strided( uplo, trans, diag, N, A, sa1, sa2, 0, x, 1, 0 );
					msg = uplo + '/' + trans + '/' + diag + '/' + layout;
					assertArrayClose( x, expected, 1.0e-12, msg );
				}
			}
		}
	}
});


// ZERO SKIPS (ticket 0156) //

// The reference skips the update of a column whose x entry is zero
// (`IF (X(J).NE.ZERO)`, no-transpose only), so an Inf or NaN in a column that
// a zero of x selects never reaches the result, and a -0 in x is never
// multiplied by a negative diagonal. The Fortran zs_* cases (test_dtrmv.f90)
// use dyadic values, so every summation order gives the same bits; any NaN
// matches any NaN. Entries the call must not read are NaN.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^zs_.*\.json$/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

/**
* Returns the flags a zero-skip case name encodes.
*
* @private
* @param {string} name - case name
* @returns {Object} flags
*/
function zsFlags( name ) {
	const p = name.split( '_' );
	return {
		'uplo': ( p[ 1 ] === 'u' ) ? 'upper' : 'lower',
		'trans': ( p[ 2 ] === 'n' ) ? 'no-transpose' : 'transpose',
		'diag': ( p[ 3 ] === 'n' ) ? 'non-unit' : 'unit'
	};
}

/**
* Returns the right-hand sides to run a case with: the fixture's stride and, for a unit stride, the reversed vector with a stride of -1. Two guard entries (9) on each side of the vector must come back unchanged.
*
* @private
* @param {Object} tc - test case
* @returns {Array} [ x, strideX, offsetX, expected ]
*/
function zsVectors( tc ) {
	const g = [ '4022000000000000', '4022000000000000' ];
	const out = [ [ Float64Array.from( g.concat( tc.x0, g ), fromHex ), tc.incx, 2, g.concat( tc.x, g ) ] ];
	if ( tc.incx === 1 ) {
		out.push( [ Float64Array.from( g.concat( tc.x0.slice().reverse(), g ), fromHex ), -1, tc.x0.length + 1, g.concat( tc.x.slice().reverse(), g ) ] );
	}
	return out;
}

/**
* Asserts that doubles match a Fortran fixture's bit patterns, signed zeros included; any NaN matches any NaN.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} expected - expected IEEE 754 bit patterns
* @param {string} msg - assertion message
*/
function assertBits( actual, expected, msg ) {
	let e;
	let i;
	assertReference( actual, expected, msg );
	for ( i = 0; i < expected.length; i++ ) {
		e = fromHex( expected[ i ] );
		assert.ok( Object.is( actual[ i ], e ) || ( Number.isNaN( actual[ i ] ) && Number.isNaN( e ) ), msg + '[' + i + ']: expected ' + toHex( e ) + ', got ' + toHex( actual[ i ] ) );
	}
}

test( 'strided: zero entries of x skip their columns as in the reference (ticket 0156)', function t() {
	let layouts;
	let layout;
	let flags;
	let read;
	let msg;
	let tc;
	let A;
	let v;
	let i;
	let j;
	let k;
	let l;
	let N;
	assert.equal( ZS_CASES.length, 50, 'case count' );
	for ( k = 0; k < ZS_CASES.length; k++ ) {
		tc = ZS_CASES[ k ];
		flags = zsFlags( tc.name );
		N = Math.round( Math.sqrt( tc.A.length ) );

		// [ strideA1, strideA2, offsetA ]: column-major, row-major, both reversed, and mixed:
		layouts = [
			[ 1, N, 0 ],
			[ N, 1, 0 ],
			[ -1, -N, ( N * N ) - 1 ],
			[ -N, 1, N * ( N - 1 ) ]
		];
		for ( l = 0; l < layouts.length; l++ ) {
			layout = layouts[ l ];
			A = new Float64Array( N * N ).fill( NaN );
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < N; i++ ) {
					read = ( flags.uplo === 'upper' ) ? ( i < j ) : ( i > j );
					if ( read || ( i === j && flags.diag === 'non-unit' ) ) {
						A[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = fromHex( tc.A[ i + ( N * j ) ] );
					}
				}
			}
			const vs = zsVectors( tc );
			for ( v = 0; v < vs.length; v++ ) {
				msg = tc.name + ' layout ' + layout.join( ',' ) + ' strideX ' + vs[ v ][ 1 ];
				dtrmv( flags.uplo, flags.trans, flags.diag, N, A, layout[ 0 ], layout[ 1 ], layout[ 2 ], vs[ v ][ 0 ], vs[ v ][ 1 ], vs[ v ][ 2 ] );
				// Every branch sums in the reference's order and a real routine has no mixed arithmetic, so the sign of every zero is the reference's in either mode:
				assertBits( vs[ v ][ 0 ], vs[ v ][ 3 ], msg );
			}
		}
	}
});


// REFERENCE ORDER (ticket 0133) //

// Each output is the reference's one left-to-right chain from the diagonal product outward. The Fortran refOrder_* cases (test_dtrmv.f90) use mixed magnitudes and near-cancelling data, so any other order of summation shows in the last bits. Column-major A runs one blocked form and row-major A the other; every layout and stride of the same logical problem must give the reference's bits. Entries the call must not read are NaN.

const RO_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^refOrder_.*\.json$/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

test( 'strided: results match the reference bit for bit in every layout (ticket 0133)', function t() {
	let layouts;
	let layout;
	let strides;
	let flags;
	let size;
	let msg;
	let ox;
	let sx;
	let tc;
	let A;
	let x;
	let i;
	let j;
	let k;
	let l;
	let s;
	let N;
	assert.equal( RO_CASES.length, 16, 'case count' );
	for ( k = 0; k < RO_CASES.length; k++ ) {
		tc = RO_CASES[ k ];
		flags = zsFlags( tc.name.replace( 'refOrder', 'ro' ) );
		N = tc.N;

		// [ strideA1, strideA2, offsetA ]: column-major, row-major, a general layout, and both reversed:
		layouts = [
			[ 1, N, 0 ],
			[ N, 1, 0 ],
			[ 2, ( 2 * N ) + 3, 1 ],
			[ -1, -N, ( N * N ) - 1 ]
		];
		strides = [ 1, -1, 2, -3 ];
		for ( l = 0; l < layouts.length; l++ ) {
			layout = layouts[ l ];
			size = 1 + layout[ 2 ] + ( ( N - 1 ) * ( Math.abs( layout[ 0 ] ) + Math.abs( layout[ 1 ] ) ) );
			A = new Float64Array( size ).fill( NaN );
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < N; i++ ) {
					A[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = fromHex( tc.A[ i + ( N * j ) ] );
				}
			}
			for ( s = 0; s < strides.length; s++ ) {
				sx = strides[ s ];
				ox = ( sx < 0 ) ? ( N - 1 ) * -sx : 0;
				x = new Float64Array( 1 + ( ( N - 1 ) * Math.abs( sx ) ) ).fill( NaN );
				for ( i = 0; i < N; i++ ) {
					x[ ox + ( i * sx ) ] = fromHex( tc.x0[ i ] );
				}
				dtrmv( flags.uplo, flags.trans, flags.diag, N, A, layout[ 0 ], layout[ 1 ], layout[ 2 ], x, sx, ox );
				msg = tc.name + ' layout ' + layout.join( ',' ) + ' strideX ' + sx;
				const out = new Float64Array( N );
				for ( i = 0; i < N; i++ ) {
					out[ i ] = x[ ox + ( i * sx ) ];
				}
				assertReference( out, tc.x, msg );
			}
		}
	}
});
