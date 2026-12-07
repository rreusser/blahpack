/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtrmm from './../lib/strided.js';
import { assertReference, fromHex } from './../../../../test/harness/exact.js';
const strided = dtrmm;

import left_upper_n from './fixtures/left_upper_n.json' with { type: 'json' };
import left_lower_n from './fixtures/left_lower_n.json' with { type: 'json' };
import left_upper_t from './fixtures/left_upper_t.json' with { type: 'json' };
import left_lower_t from './fixtures/left_lower_t.json' with { type: 'json' };
import right_upper_n from './fixtures/right_upper_n.json' with { type: 'json' };
import right_lower_n from './fixtures/right_lower_n.json' with { type: 'json' };
import right_upper_t from './fixtures/right_upper_t.json' with { type: 'json' };
import right_lower_t from './fixtures/right_lower_t.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import unit_diag from './fixtures/unit_diag.json' with { type: 'json' };

const fixtures = {
	'left_upper_n': left_upper_n,
	'left_lower_n': left_lower_n,
	'left_upper_t': left_upper_t,
	'left_lower_t': left_lower_t
};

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
	let relErr, i;
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		if ( !( relErr <= tol ) ) {
			throw new Error( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
		}
	}
}

/**
* SetupTriUpper3.
*
* @private
* @param {*} a - a
*/
function setupTriUpper3( a ) {
	// Upper tri 3x3 col-major LDA=3: [2 3 4; 0 5 6; 0 0 7]
	a[ 0 ] = 2; a[ 3 ] = 3; a[ 6 ] = 4;
	a[ 4 ] = 5; a[ 7 ] = 6;
	a[ 8 ] = 7;
}

/**
* SetupTriLower3.
*
* @private
* @param {*} a - a
*/
function setupTriLower3( a ) {
	// Lower tri 3x3 col-major LDA=3: [2 0 0; 3 5 0; 4 6 7]
	a[ 0 ] = 2; a[ 1 ] = 3; a[ 2 ] = 4;
	a[ 4 ] = 5; a[ 5 ] = 6;
	a[ 8 ] = 7;
}

/**
* SetupB3x2.
*
* @private
* @param {*} b - b
*/
function setupB3x2( b ) {
	b[ 0 ] = 1; b[ 1 ] = 2; b[ 2 ] = 3;
	b[ 3 ] = 4; b[ 4 ] = 5; b[ 5 ] = 6;
}

const cases = [
	{
		'name': 'left_upper_n',
		's': 'left',
		'u': 'upper',
		't': 'no-transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriUpper3,
		'aLda': 3
	}, // eslint-disable-line max-len
	{
		'name': 'left_lower_n',
		's': 'left',
		'u': 'lower',
		't': 'no-transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriLower3,
		'aLda': 3
	}, // eslint-disable-line max-len
	{
		'name': 'left_upper_t',
		's': 'left',
		'u': 'upper',
		't': 'transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriUpper3,
		'aLda': 3
	}, // eslint-disable-line max-len
	{
		'name': 'left_lower_t',
		's': 'left',
		'u': 'lower',
		't': 'transpose',
		'd': 'non-unit',
		'm': 3,
		'n': 2,
		'al': 1,
		'aFn': setupTriLower3,
		'aLda': 3
	} // eslint-disable-line max-len
];

cases.forEach( function forEach( c ) {
	test( 'dtrmm: ' + c.name, function t() {
		const tc = fixtures[ c.name ];
		const a = new Float64Array( 16 );
		const b = new Float64Array( 16 );
		c.aFn( a );
		setupB3x2( b );
		dtrmm( c.s, c.u, c.t, c.d, c.m, c.n, c.al, a, 1, c.aLda, 0, b, 1, 3, 0 );
		assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
	});
});

test( 'dtrmm: right upper N', function t() {

	const tc = right_upper_n;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 2 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'upper', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: right lower N', function t() {

	const tc = right_lower_n;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 1 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'lower', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: right upper T', function t() {

	const tc = right_upper_t;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 2 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'upper', 'transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: right lower T', function t() {

	const tc = right_lower_t;
	const a = new Float64Array( 16 );
	a[ 0 ] = 2;
	a[ 1 ] = 3;
	a[ 3 ] = 5;
	const b = new Float64Array( 16 );
	b[ 0 ] = 1;
	b[ 1 ] = 2;
	b[ 2 ] = 3;
	b[ 3 ] = 4;
	b[ 4 ] = 5;
	b[ 5 ] = 6;
	dtrmm( 'right', 'lower', 'transpose', 'non-unit', 3, 2, 1.0, a, 1, 2, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: alpha=0', function t() {

	const tc = alpha_zero;
	const a = new Float64Array( 16 );
	setupTriUpper3( a );
	const b = new Float64Array( 16 );
	setupB3x2( b );
	dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', 3, 2, 0.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
});

test( 'dtrmm: M=0 quick return', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( [ 99 ] );
	dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, 1.0, a, 1, 1, 0, b, 1, 1, 0 ); // eslint-disable-line max-len
	if ( b[ 0 ] !== 99 ) {
		throw new Error( 'B changed on M=0' );
	}
});

test( 'dtrmm: unit diag', function t() {

	const tc = unit_diag;
	const a = new Float64Array( 16 );
	a[ 0 ] = 99;
	a[ 3 ] = 3;
	a[ 6 ] = 4;
	a[ 4 ] = 99;
	a[ 7 ] = 6;
	a[ 8 ] = 99;
	const b = new Float64Array( 16 );
	setupB3x2( b );
	dtrmm( 'left', 'upper', 'no-transpose', 'unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b, 0, tc.b.length ), tc.b, 1e-14, 'B' ); // eslint-disable-line max-len
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid side', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'invalid', 'upper', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid uplo', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'invalid', 'no-transpose', 'non-unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid transa', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'invalid', 'non-unit', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'invalid', 3, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws RangeError for negative M', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', -1, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', 3, -1, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// TILED-PATH TESTS //

/**
* Returns op(A)[r][c] for a triangular matrix, honoring the stored triangle and unit diagonal.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of first dimension
* @param {integer} sa2 - stride of second dimension
* @param {NonNegativeInteger} r - row index of op(A)
* @param {NonNegativeInteger} c - column index of op(A)
* @returns {number} op(A)[r][c]
*/
function entA( uplo, transa, diag, A, sa1, sa2, r, c ) {
	let rr, cc;
	if ( transa === 'no-transpose' ) {
		rr = r;
		cc = c;
	} else {
		rr = c;
		cc = r;
	}
	if ( rr === cc ) {
		return ( diag === 'unit' ) ? 1.0 : A[ ( rr * sa1 ) + ( cc * sa2 ) ];
	}
	if ( ( uplo === 'upper' && rr < cc ) || ( uplo === 'lower' && rr > cc ) ) {
		return A[ ( rr * sa1 ) + ( cc * sa2 ) ];
	}
	return 0.0;
}

/**
* Naive reference dtrmm: B := alpha*op(A)*B or B := alpha*B*op(A), in-place.
*
* @private
* @param {string} side - `'left'` or `'right'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of first dimension of A
* @param {integer} sa2 - stride of second dimension of A
* @param {Float64Array} B - matrix, modified in-place
* @param {integer} sb1 - stride of first dimension of B
* @param {integer} sb2 - stride of second dimension of B
* @returns {Float64Array} B
*/
function naiveTrmm( side, uplo, transa, diag, M, N, alpha, A, sa1, sa2, B, sb1, sb2 ) { // eslint-disable-line max-params
	let sum, i, j, l;
	const Bold = [];
	for ( i = 0; i < M; i++ ) {
		Bold.push( [] );
		for ( j = 0; j < N; j++ ) {
			Bold[ i ].push( B[ ( i * sb1 ) + ( j * sb2 ) ] );
		}
	}
	const K = ( side === 'left' ) ? M : N;
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			sum = 0.0;
			for ( l = 0; l < K; l++ ) {
				if ( side === 'left' ) {
					sum += entA( uplo, transa, diag, A, sa1, sa2, i, l ) * Bold[ l ][ j ];
				} else {
					sum += Bold[ i ][ l ] * entA( uplo, transa, diag, A, sa1, sa2, l, j );
				}
			}
			B[ ( i * sb1 ) + ( j * sb2 ) ] = alpha * sum;
		}
	}
	return B;
}

test( 'strided: tiled main paths + remainders (9x7 and 12x12, all side/uplo/transa/diag combos, both layouts)', function t() {
	let expected, stored, transa, layout, side, uplo, diag, Bact, msg, sa1, sa2;
	let sb1, sb2, sh, cs, A, M, N, K, i, r, c;
	const shapes = [ [ 9, 7 ], [ 12, 12 ] ];
	for ( sh = 0; sh < shapes.length; sh++ ) {
		M = shapes[ sh ][ 0 ];
		N = shapes[ sh ][ 1 ];
		for ( cs = 0; cs < 32; cs++ ) {
			side = ( cs & 1 ) ? 'right' : 'left';
			uplo = ( cs & 2 ) ? 'lower' : 'upper';
			transa = ( cs & 4 ) ? 'transpose' : 'no-transpose';
			diag = ( cs & 8 ) ? 'unit' : 'non-unit';
			layout = ( cs & 16 ) ? 'row' : 'col';
			K = ( side === 'left' ) ? M : N;
			sa1 = ( layout === 'col' ) ? 1 : K;
			sa2 = ( layout === 'col' ) ? K : 1;
			sb1 = ( layout === 'col' ) ? 1 : N;
			sb2 = ( layout === 'col' ) ? M : 1;
			// Poison the unstored triangle (and the diagonal for `diag` = 'unit') with NaN so any illegal read of A fails loudly:
			A = new Float64Array( K * K );
			for ( r = 0; r < K; r++ ) {
				for ( c = 0; c < K; c++ ) {
					stored = ( uplo === 'upper' ) ? ( r <= c ) : ( r >= c );
					if ( r === c ) {
						A[ ( r * sa1 ) + ( c * sa2 ) ] = ( diag === 'unit' ) ? NaN : 2.0 + Math.sin( r + 1.0 );
					} else if ( stored ) {
						A[ ( r * sa1 ) + ( c * sa2 ) ] = Math.sin( ( r * K ) + c + 1.0 ) / K;
					} else {
						A[ ( r * sa1 ) + ( c * sa2 ) ] = NaN;
					}
				}
			}
			Bact = new Float64Array( M * N );
			for ( i = 0; i < M * N; i++ ) {
				Bact[ i ] = Math.cos( i + 0.5 );
			}
			expected = naiveTrmm( side, uplo, transa, diag, M, N, 0.7, A, sa1, sa2, new Float64Array( Bact ), sb1, sb2 );
			strided( side, uplo, transa, diag, M, N, 0.7, A, sa1, sa2, 0, Bact, sb1, sb2, 0 );
			msg = M + 'x' + N + ' ' + side + '/' + uplo + '/' + transa + '/' + diag + '/' + layout + ' B';
			assertArrayClose( Bact, expected, 1e-12, msg );
		}
	}
});

test( 'strided: empty matrices (M=0 or N=0) leave B untouched', function t() {
	let i;
	const a = new Float64Array( 16 );
	const b = new Float64Array( 16 );
	for ( i = 0; i < b.length; i++ ) {
		b[ i ] = i + 1.0;
	}
	const expected = Array.prototype.slice.call( b );
	strided( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	strided( 'left', 'upper', 'no-transpose', 'non-unit', 3, 0, 1.0, a, 1, 3, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.prototype.slice.call( b ), expected, 0.0, 'B' );
});


// ZERO SKIPS (ticket 0156) //

// The reference skips an update whose multiplier is zero (`IF (B(K,J).NE.ZERO)`
// on the left with no transpose, `IF (A(K,J).NE.ZERO)` on the right). A call
// whose A holds an Inf or NaN (or a zero diagonal, or whose B holds one next to
// a zero in A) runs the reference order with those skips, so it must match the
// Fortran fixtures bit for bit, signed zeros included. The b_inf left cases run
// the tiled path, which agrees with the reference except in rounding.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_RE = /^(nonfinite|zero_diag|b_inf|alpha_inf)_(left|right)_(upper|lower)_([nt])_([nu])$/;
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return ZS_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

// [ strideX1, strideX2, offsetX ] for a 5x5 matrix in a 27-element buffer:
const ZS_LAYOUTS = [
	[ 1, 5, 0 ],
	[ 5, 1, 0 ],
	[ -1, -5, 26 ],
	[ -5, 1, 22 ]
];

/**
* Returns the 5x5 A and B (column-major) of the Fortran zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function zsMatrices( kind ) {
	const A = new Float64Array( 25 );
	const B = new Float64Array([
		0, -0, 0, 0, -0,
		1, -0, 0, 0, 0,
		-0, 2, 0, 1, 0,
		3, -1, 0.5, 2, -4,
		0, 0, -0, 0, 1
	]);
	const strict = [
		[ 0, 1, 0 ], [ 0, 2, 1.25 ], [ 0, 3, 1.5 ], [ 0, 4, -2 ],
		[ 1, 2, 0.25 ], [ 1, 3, 0 ], [ 1, 4, -0.75 ], [ 2, 3, 3 ],
		[ 2, 4, -0.5 ], [ 3, 4, 0 ]
	];
	let v;
	let k;
	for ( k = 0; k < strict.length; k++ ) {
		v = strict[ k ][ 2 ];
		if ( kind === 'nonfinite' && k === 1 ) {
			v = Infinity;
		} else if ( kind === 'nonfinite' && k === 6 ) {
			v = NaN;
		}
		A[ strict[ k ][ 0 ] + ( 5 * strict[ k ][ 1 ] ) ] = v;
		A[ strict[ k ][ 1 ] + ( 5 * strict[ k ][ 0 ] ) ] = v;
	}
	A[ 0 ] = 2;
	A[ 6 ] = ( kind === 'zero_diag' ) ? 0 : -1;
	A[ 12 ] = 4;
	A[ 18 ] = ( kind === 'zero_diag' ) ? 0 : 0.5;
	A[ 24 ] = -3;
	if ( kind === 'b_inf' ) {
		B[ 17 ] = Infinity;
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Copies a column-major 5x5 matrix into a NaN-poisoned 27-element buffer.
*
* @private
* @param {Float64Array} src - column-major source
* @param {Array} layout - strides and offset
* @param {Function} keep - predicate on (row, column): copy the entry, else poison it
* @returns {Float64Array} buffer
*/
function zsPlace( src, layout, keep ) {
	const out = new Float64Array( 27 ).fill( NaN );
	let i;
	let j;
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			if ( keep( i, j ) ) {
				out[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = src[ i + ( 5 * j ) ];
			}
		}
	}
	return out;
}

/**
* Asserts the tiled path's result: NaN and Inf where the reference has them, finite values to rounding.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} hex - expected bit patterns
* @param {string} msg - message
*/
function zsAssertClose( actual, hex, msg ) {
	let e;
	let i;
	for ( i = 0; i < hex.length; i++ ) {
		e = fromHex( hex[ i ] );
		if ( Number.isNaN( e ) || !Number.isFinite( e ) ) {
			assert.ok( Object.is( actual[ i ], e ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		} else {
			assert.ok( Math.abs( actual[ i ] - e ) <= 1.0e-14 * ( ( e === 0.0 ) ? 1.0 : Math.abs( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		}
	}
}

/**
* Returns the alpha of a Fortran zero-skip case.
*
* @private
* @param {string} kind - case kind
* @param {string} diag - diagonal type
* @returns {number} alpha
*/
function zsAlpha( kind, diag ) {
	if ( kind === 'alpha_inf' ) {
		return Infinity;
	}
	return ( diag === 'unit' ) ? -2.0 : 1.0;
}

test( 'dtrmm: zero skips with non-finite values match the reference (ticket 0156)', function t() {
	const flags = {
		'n': 'no-transpose',
		't': 'transpose'
	};
	let layout;
	let upper;
	let diag;
	let side;
	let out;
	let tc;
	let mt;
	let m;
	let A;
	let B;
	let M;
	let N;
	let i;
	let j;
	const failed = [];
	assert.ok( ZS_CASES.length >= 24, 'loaded the zero-skip fixtures' );
	for ( tc of ZS_CASES ) {
		m = ZS_RE.exec( tc.name );
		side = m[ 2 ];
		upper = ( m[ 3 ] === 'upper' );
		diag = ( m[ 5 ] === 'u' ) ? 'unit' : 'non-unit';
		M = ( side === 'left' ) ? 5 : 4;
		N = ( side === 'left' ) ? 4 : 5;
		mt = zsMatrices( m[ 1 ] );
		for ( layout of ZS_LAYOUTS ) {
			// Poison what the routine must not read: the other triangle, and the diagonal when unit.
			A = zsPlace( mt.A, layout, function keepA( r, c ) {
				if ( r === c ) {
					return diag === 'non-unit';
				}
				return ( upper ) ? ( r < c ) : ( r > c );
			});
			B = zsPlace( mt.B, layout, function keepB() {
				return true;
			});
			strided( side, m[ 3 ], flags[ m[ 4 ] ], diag, M, N, zsAlpha( m[ 1 ], diag ), A, layout[ 0 ], layout[ 1 ], layout[ 2 ], B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
			out = new Float64Array( 25 );
			for ( j = 0; j < 5; j++ ) {
				for ( i = 0; i < 5; i++ ) {
					out[ i + ( 5 * j ) ] = B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ];
				}
			}
			try {
				if ( m[ 1 ] === 'b_inf' && side === 'left' ) {
					zsAssertClose( out, tc.B, tc.name );
				} else {
					assertReference( out, tc.B, tc.name );
				}
			} catch ( err ) {
				failed.push( tc.name + ' (layout ' + layout.join( ',' ) + '): ' + err.message );
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every zero-skip case matches' );
});

// A finite B on the right side with zeros in A's strict triangle (the
// reference skips those updates, `IF (A(K,J).NE.ZERO)`) runs the tiled path:
// within rounding of the reference, and bit for bit the same in every storage
// layout, whatever is stored outside B (NaN or finite padding). M = 3 is one
// short of a 4-row block, so a scan that read past a column would see the
// padding.

const FB_RE = /^finite_b_right_(upper|lower)_([nt])_([nu])$/;
const FB_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return FB_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

// [ strideB1, strideB2, offsetB ] for a 3x5 B in a 64-element buffer, every one with room to spare around B:
const FB_LAYOUTS = [
	[ 1, 5, 10 ],
	[ 7, 1, 10 ],
	[ -1, -5, 32 ],
	[ -7, 1, 24 ]
];

test( 'dtrmm: right side, finite B, zeros in A: tiled path, layout- and padding-invariant (ticket 0156)', function t() {
	const flags = {
		'n': 'no-transpose',
		't': 'transpose'
	};
	let layout;
	let first;
	let upper;
	let alpha;
	let diag;
	let out;
	let pad;
	let tc;
	let mt;
	let m;
	let A;
	let B;
	let i;
	let j;
	assert.equal( FB_CASES.length, 8, 'loaded the finite_b fixtures' );
	mt = zsMatrices( 'finite_b' );
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			mt.B[ i + ( 5 * j ) ] = ( ( 7 * ( i + 1 ) ) + ( 3 * ( j + 1 ) ) ) / ( 9 + i + j + 2 );
		}
	}
	mt.B[ 1 ] = -0.0;
	mt.B[ 10 ] = -0.0;
	for ( tc of FB_CASES ) {
		m = FB_RE.exec( tc.name );
		upper = ( m[ 1 ] === 'upper' );
		diag = ( m[ 3 ] === 'u' ) ? 'unit' : 'non-unit';
		alpha = ( diag === 'unit' ) ? -2.0 : 1.0;
		first = null;
		A = zsPlace( mt.A, [ 1, 5, 0 ], function keepA( r, c ) {
			if ( r === c ) {
				return diag === 'non-unit';
			}
			return ( upper ) ? ( r < c ) : ( r > c );
		});
		for ( layout of FB_LAYOUTS ) {
			for ( pad of [ NaN, 7.5 ] ) {
				B = new Float64Array( 64 ).fill( pad );
				for ( j = 0; j < 5; j++ ) {
					for ( i = 0; i < 3; i++ ) {
						B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = mt.B[ i + ( 5 * j ) ];
					}
				}
				strided( 'right', m[ 1 ], flags[ m[ 2 ] ], diag, 3, 5, alpha, A, 1, 5, 0, B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
				out = new Float64Array( 25 );
				for ( j = 0; j < 5; j++ ) {
					for ( i = 0; i < 5; i++ ) {
						out[ i + ( 5 * j ) ] = ( i < 3 ) ? B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] : mt.B[ i + ( 5 * j ) ];
					}
				}
				zsAssertClose( out, tc.B, tc.name + ' (layout ' + layout.join( ',' ) + ', pad ' + pad + ')' );
				if ( first === null ) {
					first = out;
				} else {
					for ( i = 0; i < 25; i++ ) {
						assert.ok( Object.is( out[ i ], first[ i ] ), tc.name + ' (layout ' + layout.join( ',' ) + ', pad ' + pad + ')[' + i + ']: ' + out[ i ] + ' differs from ' + first[ i ] );
					}
				}
			}
		}
	}
});
