/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-params */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import dlarre from './../lib/strided.js';
import dlarrb from './../../dlarrb/lib/base.js';
import dlarrk from './../../dlarrk/lib/base.js';
import dlasq2 from './../../dlasq2/lib/base.js';
import { importWithConstants, importWithDependencies } from '../../../../test/harness/constants.js';


// FIXTURES //

const fixtures = readFileSync( resolve( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlarre.jsonl' ), 'utf8' )
	.trim()
	.split( '\n' )
	.map( function parse( line ) {
		return JSON.parse( line );
	} );

const RANGES = {
	'A': 'all',
	'V': 'value',
	'I': 'index'
};

// Fields that are allowed to differ from the fixture in the last bits, by case, and why. Every other field of every case is compared bit for bit.
//
// -   LOG3: the dqds error bound is RTOL*|W| with RTOL = LOG(DBLE(IN))*4*EPS. For a block of order IN = 3, Math.log(3) is 0x3FF193EA7AAD030A, one ulp below gfortran's LOG(3D0) = 0x3FF193EA7AAD030B, so WERR, and the gaps WGAP computed from it, differ by an ulp or so. Elementary functions are not matched to libm (docs/fortran-evaluation-order.md, "Elementary functions differ in the last bit"; ticket 0172). The eigenvalues themselves are exact.
const LOG3 = [ 'werr', 'wgap' ];
const LOOSE = {
	'split_all': LOG3,
	'split_index': LOG3,
	'split_value': LOG3,
	'singleton_index': LOG3,
	'singleton_value': LOG3,
	'singleton_value_at_vu': LOG3,
	'semidef_all': LOG3
};


// FUNCTIONS //

/**
* Returns the fixture with the given name.
*
* @private
* @param {string} name - fixture name
* @returns {Object} fixture
*/
function byName( name ) {
	let i;
	for ( i = 0; i < fixtures.length; i++ ) {
		if ( fixtures[ i ].name === name ) {
			return fixtures[ i ];
		}
	}
	throw new Error( 'missing fixture: ' + name );
}

/**
* Returns the index of logical element `k` of a strided vector of length `len`.
*
* @private
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - leading padding
* @param {NonNegativeInteger} len - logical length
* @param {NonNegativeInteger} k - logical index
* @returns {NonNegativeInteger} storage index
*/
function idx( stride, offset, len, k ) {
	if ( stride < 0 ) {
		return offset + ( ( len - 1 - k ) * -stride );
	}
	return offset + ( k * stride );
}

/**
* Allocates a strided vector whose logical elements are `vals` (zero past their end) and whose other slots hold `fill`.
*
* @private
* @param {Function} Ctor - typed array constructor
* @param {NonNegativeInteger} len - logical length
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - leading padding
* @param {*} fill - value of the unused slots
* @param {Array} vals - logical values
* @returns {TypedArray} storage
*/
function vec( Ctor, len, stride, offset, fill, vals ) {
	const out = new Ctor( offset + ( ( len - 1 ) * Math.abs( stride ) ) + 2 );
	let k;
	out.fill( fill );
	for ( k = 0; k < len; k++ ) {
		out[ idx( stride, offset, len, k ) ] = ( k < vals.length ) ? vals[ k ] : 0;
	}
	return out;
}

/**
* Returns an array of `n` copies of `v`.
*
* @private
* @param {NonNegativeInteger} n - length
* @param {*} v - value
* @returns {Array} array
*/
function fillv( n, v ) {
	return new Array( n ).fill( v );
}

/**
* Reads the logical elements of a strided vector.
*
* @private
* @param {TypedArray} x - storage
* @param {NonNegativeInteger} len - logical length
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - leading padding
* @returns {Array} logical values
*/
function read( x, len, stride, offset ) {
	const out = [];
	let k;
	for ( k = 0; k < len; k++ ) {
		out.push( x[ idx( stride, offset, len, k ) ] );
	}
	return out;
}

/**
* Runs `dlarre` (through `strided.js`) on a fixture's inputs with the given layout.
*
* @private
* @param {Object} tc - fixture
* @param {integer} stride - stride of every vector argument
* @param {NonNegativeInteger} offset - padding before every vector argument
* @param {Function} [fcn] - the `strided.js`-form implementation to call (default: `strided.js`)
* @param {boolean} [junk] - whether to fill the outputs (and the unread `e[N-1]`) with junk instead of zeros before the call
* @returns {Object} outputs
*/
function run( tc, stride, offset, fcn, junk ) {
	const N = tc.n;
	const NP = Math.max( N, 1 );
	const e0 = tc.e0.slice( 0, Math.max( N - 1, 0 ) );
	const e2 = e0.map( function sq( v ) {
		return v * v;
	} );
	const jf = ( junk ) ? fillv( NP, 99.5 ) : [];
	const ji = ( junk ) ? fillv( NP, 77 ) : [];
	const d = vec( Float64Array, NP, stride, offset, NaN, tc.d0.slice( 0, N ) );
	const e = vec( Float64Array, NP, stride, offset, NaN, ( junk ) ? e0.concat( [ 55.5 ] ) : e0 );
	const E2 = vec( Float64Array, NP, stride, offset, NaN, e2 );
	const ISPLIT = vec( Int32Array, NP, stride, offset, -9, [] );
	const w = vec( Float64Array, NP, stride, offset, NaN, jf );
	const WERR = vec( Float64Array, NP, stride, offset, NaN, jf );
	const WGAP = vec( Float64Array, NP, stride, offset, NaN, jf );
	const IBLOCK = vec( Int32Array, NP, stride, offset, -9, ji );
	const INDEXW = vec( Int32Array, NP, stride, offset, -9, ji );
	const GERS = vec( Float64Array, 2 * NP, stride, offset, NaN, ( junk ) ? fillv( 2 * NP, 99.5 ) : [] );
	const WORK = new Float64Array( offset + ( 6 * NP ) );
	const IWORK = new Int32Array( offset + ( 5 * NP ) );
	const vl = new Float64Array( [ tc.vl0 ] );
	const vu = new Float64Array( [ tc.vu0 ] );
	const nsplit = new Int32Array( 1 );
	const m = new Int32Array( 1 );
	const pivmin = new Float64Array( 1 );
	const oG = ( stride < 0 ) ? offset + ( ( ( 2 * NP ) - 1 ) * -stride ) : offset;
	const o = ( stride < 0 ) ? offset + ( ( NP - 1 ) * -stride ) : offset;
	const info = ( fcn || dlarre )( RANGES[ tc.range ], N, vl, vu, tc.il - 1, tc.iu - 1, d, stride, o, e, stride, o, E2, stride, o, tc.rtol1, tc.rtol2, tc.spltol, nsplit, ISPLIT, stride, o, m, w, stride, o, WERR, stride, o, WGAP, stride, o, IBLOCK, stride, o, INDEXW, stride, o, GERS, stride, oG, pivmin, WORK, 1, offset, IWORK, 1, offset );
	return {
		'info': info,
		'nsplit': nsplit[ 0 ],
		'm': m[ 0 ],
		'vl': vl[ 0 ],
		'vu': vu[ 0 ],
		'pivmin': pivmin[ 0 ],
		'isplit': read( ISPLIT, NP, stride, offset ),
		'd': read( d, NP, stride, offset ),
		'e': read( e, NP, stride, offset ),
		'e2': read( E2, NP, stride, offset ),
		'w': read( w, NP, stride, offset ),
		'werr': read( WERR, NP, stride, offset ),
		'wgap': read( WGAP, NP, stride, offset ),
		'iblock': read( IBLOCK, NP, stride, offset ),
		'indexw': read( INDEXW, NP, stride, offset ),
		'gers': read( GERS, 2 * NP, stride, offset ),
		'arrays': [ d, e, E2, w, WERR, WGAP, GERS ],
		'offset': offset,
		'stride': stride,
		'len': NP
	};
}

/**
* Asserts that two numbers are identical, or (for a loose field) agree to a few ulps of `scale`.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {(number|null)} scale - for a loose field, the magnitude the difference is measured against (gaps are differences of eigenvalues, so their error is relative to the eigenvalues); `null` for an exact comparison
* @param {string} msg - message
*/
function assertValue( actual, expected, scale, msg ) {
	if ( scale !== null ) {
		assert.ok( Math.abs( actual - expected ) <= 8.0 * 2.220446049250313e-16 * ( Math.abs( expected ) + scale ), msg + ': ' + actual + ' vs ' + expected );
		return;
	}
	assert.ok( Object.is( actual, expected ), msg + ': ' + actual + ' vs ' + expected );
}

/**
* Compares the outputs of a run with its fixture.
*
* @private
* @param {Object} out - outputs of `run`
* @param {Object} tc - fixture
*/
function compare( out, tc ) {
	const loose = LOOSE[ tc.name ] || [];
	const scale = tc.w.reduce( function mx( a, v ) {
		return Math.max( a, Math.abs( v ) );
	}, 0.0 );
	const fields = [ 'd', 'e', 'e2', 'w', 'werr', 'wgap', 'gers' ];
	let fld;
	let k;

	assert.strictEqual( out.info, tc.info, tc.name + ': info' );
	assert.strictEqual( out.nsplit, tc.nsplit, tc.name + ': nsplit' );
	assert.strictEqual( out.m, tc.m, tc.name + ': m' );
	assertValue( out.vl, tc.vl, null, tc.name + ': vl' );
	assertValue( out.vu, tc.vu, null, tc.name + ': vu' );
	assertValue( out.pivmin, tc.pivmin, null, tc.name + ': pivmin' );
	for ( k = 0; k < tc.nsplit; k++ ) {
		// ISPLIT is 0-based; the reference stores 1-based rows
		assert.strictEqual( out.isplit[ k ], tc.isplit[ k ] - 1, tc.name + ': isplit[' + k + ']' );
	}
	for ( fld of fields ) {
		for ( k = 0; k < tc[ fld ].length; k++ ) {
			assertValue( out[ fld ][ k ], tc[ fld ][ k ], ( loose.indexOf( fld ) >= 0 ) ? scale : null, tc.name + ': ' + fld + '[' + k + ']' );
		}
	}
	if ( tc.n > 1 && tc.info === 0 ) {
		// IBLOCK and INDEXW are 0-based; the reference's 0 ("no eigenvalue") past the M found is -1
		for ( k = 0; k < tc.n; k++ ) {
			assert.strictEqual( out.iblock[ k ], tc.iblock[ k ] - 1, tc.name + ': iblock[' + k + ']' );
			assert.strictEqual( out.indexw[ k ], tc.indexw[ k ] - 1, tc.name + ': indexw[' + k + ']' );
		}
	} else {
		for ( k = 0; k < tc.m; k++ ) {
			assert.strictEqual( out.iblock[ k ], tc.iblock[ k ] - 1, tc.name + ': iblock[' + k + ']' );
			assert.strictEqual( out.indexw[ k ], tc.indexw[ k ] - 1, tc.name + ': indexw[' + k + ']' );
		}
	}
}

/**
* Asserts that the slots of each float array outside its logical vector still hold NaN.
*
* @private
* @param {Object} out - outputs of `run`
* @param {string} name - case name
*/
function assertPadding( out, name ) {
	let used;
	let len;
	let i;
	let j;
	let k;
	for ( j = 0; j < out.arrays.length; j++ ) {
		len = ( j === out.arrays.length - 1 ) ? 2 * out.len : out.len;
		used = {};
		for ( k = 0; k < len; k++ ) {
			used[ idx( out.stride, out.offset, len, k ) ] = true;
		}
		for ( i = 0; i < out.arrays[ j ].length; i++ ) {
			if ( !used[ i ] ) {
				assert.ok( Number.isNaN( out.arrays[ j ][ i ] ), name + ': array ' + j + ' slot ' + i + ' was written' );
			}
		}
	}
}

/**
* Imports `base.js` with some of its constants replaced.
*
* @private
* @param {Object} constants - replacements
* @returns {Promise<Function>} `base.js` with the replacements
*/
async function baseWith( constants ) {
	return ( await importWithConstants( new URL( './../lib/base.js', import.meta.url ), constants ) ).default;
}

/**
* Imports `base.js` with some of its dependencies replaced.
*
* @private
* @param {Object} deps - replacements, by import specifier
* @returns {Promise<Function>} `base.js` with the replacements
*/
async function baseWithDeps( deps ) {
	return ( await importWithDependencies( new URL( './../lib/base.js', import.meta.url ), deps ) ).default;
}


// TESTS //

test( 'dlarre is a function', function t() {
	assert.strictEqual( typeof dlarre, 'function', 'is a function' );
});

test( 'dlarre has the expected arity', function t() {
	assert.strictEqual( dlarre.length, 48, 'arity' );
});

for ( const tc of fixtures ) {
	test( 'dlarre: ' + tc.name + ' matches the reference', function t() {
		compare( run( tc, 1, 0 ), tc );
	});
}

test( 'dlarre: every case is invariant under strides and offsets', function t() {
	const layouts = [ [ 2, 3 ], [ -1, 0 ], [ -3, 2 ] ];
	let layout;
	let out;
	let tc;
	for ( tc of fixtures ) {
		for ( layout of layouts ) {
			out = run( tc, layout[ 0 ], layout[ 1 ] );
			compare( out, tc );
			assertPadding( out, tc.name );
		}
	}
});

test( 'dlarre: writes every output it defines (outputs filled with junk on entry)', function t() {
	let tc;
	for ( tc of fixtures ) {
		// Every compared output is written when N > 1 and the call succeeds, and when N = 1 and the eigenvalue is wanted
		if ( ( tc.n > 1 && tc.info === 0 ) || ( tc.n === 1 && tc.m === 1 ) ) {
			compare( run( tc, 1, 0, null, true ), tc );
		}
	}
});

test( 'dlarre: the 1-by-1 case stores the eigenvalue only when it is wanted', function t() {
	const out = run( byName( 'n1_value_out' ), 1, 0 );
	assert.strictEqual( out.m, 0, 'm' );
	assert.strictEqual( out.e[ 0 ], 0.0, 'shift' );
	assert.strictEqual( out.iblock[ 0 ], 0, 'IBLOCK untouched' );
	assert.strictEqual( out.gers[ 0 ], 0.0, 'GERS untouched' );
});

test( 'dlarre: the 1-by-1 case with range index stores the eigenvalue only for il = 0, iu = 0 (0-based)', function t() {
	const tc = byName( 'n1_index' );
	let out;

	// The reference case IL = IU = 1 (`run` passes the fixture's 1-based il, iu minus one):
	out = run( tc, 1, 0 );
	compare( out, tc );
	assert.strictEqual( out.m, 1, 'm' );
	assert.strictEqual( out.w[ 0 ], tc.d0[ 0 ], 'w' );
	assert.strictEqual( out.iblock[ 0 ], 0, 'IBLOCK (0-based)' );
	assert.strictEqual( out.indexw[ 0 ], 0, 'INDEXW (0-based)' );

	// il = 0, iu = 1 (beyond N - 1) or il = iu = 1 asks for no stored eigenvalue: as for range value outside (vl, vu], nothing but the shift is written.
	out = run( Object.assign( {}, tc, {
		'il': 1,
		'iu': 2
	}), 1, 0 );
	assert.strictEqual( out.info, 0, 'info (il = 0, iu = 1)' );
	assert.strictEqual( out.m, 0, 'm (il = 0, iu = 1)' );
	assert.strictEqual( out.e[ 0 ], 0.0, 'shift (il = 0, iu = 1)' );
	assert.strictEqual( out.w[ 0 ], 0.0, 'w untouched (il = 0, iu = 1)' );
	assert.strictEqual( out.gers[ 0 ], 0.0, 'GERS untouched (il = 0, iu = 1)' );
	out = run( Object.assign( {}, tc, {
		'il': 2,
		'iu': 2
	}), 1, 0 );
	assert.strictEqual( out.m, 0, 'm (il = iu = 1)' );
	assert.strictEqual( out.w[ 0 ], 0.0, 'w untouched (il = iu = 1)' );
});

test( 'dlarre: a failed dlarrd leaves vl and vu as given (info = -1)', function t() {
	const tc = byName( 'n5_value_bad' );
	const out = run( tc, 1, 0 );
	assert.strictEqual( out.info, -1, 'info' );
	assert.strictEqual( out.vl, 2.0, 'vl' );
	assert.strictEqual( out.vu, 1.0, 'vu' );
	assert.strictEqual( out.m, 0, 'm' );
	assert.strictEqual( out.iblock[ 0 ], 0, 'IBLOCK untouched' );
});

test( 'dlarre: the shift of each block is stored at the last row of the block in e', function t() {
	const out = run( byName( 'split_all' ), 1, 0 );
	const tc = byName( 'split_all' );
	assert.strictEqual( out.e[ 0 ], 0.0, 'singleton block shift' );
	assert.ok( Object.is( out.e[ 3 ], tc.e[ 3 ] ), 'block 2 shift' );
	assert.ok( Object.is( out.e[ 7 ], tc.e[ 7 ] ), 'block 3 shift' );
});

test( 'dlarre: at the next-to-last try, the shift falls back to the fudged Gerschgorin bound', async function t() {
	// With MAXTRY = 2, the first rejected shift (too much element growth) is already the next-to-last try
	const fcn = await baseWith( {
		'MAXTRY': 2
	});
	const eps = 2.220446049250313e-16;
	let spdiam;
	let right;
	let left;
	let name;
	let out;
	let gl;
	let gu;
	let tc;
	let N;
	let k;
	for ( name of [ 'retry_shift', 'retry_shift_7' ] ) {
		tc = byName( name );
		out = run( tc, 1, 0, fcn );
		N = tc.n;
		gl = tc.d0[ 0 ];
		gu = tc.d0[ 0 ];
		for ( k = 0; k < N; k++ ) {
			gl = Math.min( gl, out.gers[ 2 * k ] );
			gu = Math.max( gu, out.gers[ ( 2 * k ) + 1 ] );
		}
		spdiam = gu - gl;
		left = gl - ( 2.0 * spdiam * eps * N ) - ( 2.0 * 2.0 * out.pivmin );
		right = gu + ( 2.0 * spdiam * eps * N ) + ( 2.0 * 2.0 * out.pivmin );
		assert.strictEqual( out.info, 0, name + ': info' );
		assert.strictEqual( out.m, tc.m, name + ': m' );
		assert.ok( out.e[ N - 1 ] === left || out.e[ N - 1 ] === right, name + ': shift ' + out.e[ N - 1 ] + ' is a fudged Gerschgorin bound (' + left + ', ' + right + ')' );
		assert.notStrictEqual( out.e[ N - 1 ], tc.e[ N - 1 ], name + ': differs from the shift of the full retry sequence' );
	}
});

test( 'dlarre: the fudged Gerschgorin shift at the left end of the spectrum gives a definite representation', async function t() {
	// semidef2_index: the dqds shift at the left end is rejected (indefinite L*D*L^T); with MAXTRY = 2 the second try is already the fudged bound below the block's Gerschgorin interval
	const fcn = await baseWith( {
		'MAXTRY': 2
	});
	const tc = byName( 'semidef2_index' );
	const out = run( tc, 1, 0, fcn );
	const iend = out.isplit[ 0 ];
	let gl = tc.d0[ 0 ];
	let k;
	for ( k = 0; k <= iend; k++ ) {
		gl = Math.min( gl, out.gers[ 2 * k ] );
	}
	assert.strictEqual( out.info, 0, 'info' );
	assert.strictEqual( out.m, tc.m, 'm' );
	assert.ok( out.e[ iend ] < gl, 'shift ' + out.e[ iend ] + ' lies below the Gerschgorin bound ' + gl );
	for ( k = 0; k <= iend; k++ ) {
		assert.ok( out.d[ k ] > 0.0, 'd[' + k + '] > 0: a positive definite representation' );
	}
});

test( 'dlarre: returns 2 when no shift gives an acceptable representation within MAXTRY tries', async function t() {
	// With MAXTRY = 1, the first rejected shift is the last; the singleton block before it has been stored
	const fcn = await baseWith( {
		'MAXTRY': 1
	});
	const out = run( byName( 'semidef2_split_all' ), 1, 0, fcn );
	assert.strictEqual( out.info, 2, 'info' );
	assert.strictEqual( out.m, 1, 'm' );
});

/**
* Returns a replacement for a dependency that returns `info` on its `k`-th call and otherwise calls `fcn`.
*
* @private
* @param {Function} fcn - dependency
* @param {PositiveInteger} k - failing call
* @param {integer} info - status to return
* @returns {Function} replacement
*/
function failOnCall( fcn, k, info ) {
	let calls = 0;
	return function replacement( ...args ) {
		calls += 1;
		if ( calls === k ) {
			return info;
		}
		return fcn( ...args );
	};
}

test( 'dlarre: returns -1 when dlarrk fails for the leftmost eigenvalue of a block', async function t() {
	// split_all: a singleton block, then blocks of order 3 and 4; the third dlarrk call is the first one of the last block
	const fcn = await baseWithDeps( {
		'../../dlarrk/lib/base.js': failOnCall( dlarrk, 3, -1 )
	});
	const out = run( byName( 'split_all' ), 1, 0, fcn );
	assert.strictEqual( out.info, -1, 'info' );
	assert.strictEqual( out.m, 4, 'm: the eigenvalues of the blocks before the failure' );
});

test( 'dlarre: returns -1 when dlarrk fails for the rightmost eigenvalue of a block', async function t() {
	const fcn = await baseWithDeps( {
		'../../dlarrk/lib/base.js': failOnCall( dlarrk, 4, -1 )
	});
	const out = run( byName( 'split_all' ), 1, 0, fcn );
	assert.strictEqual( out.info, -1, 'info' );
	assert.strictEqual( out.m, 4, 'm' );
});

test( 'dlarre: returns -4 when dlarrb fails', async function t() {
	// twoblock_value: bisection in both blocks; the second dlarrb call fails
	const fcn = await baseWithDeps( {
		'../../dlarrb/lib/base.js': failOnCall( dlarrb, 2, 1 )
	});
	const out = run( byName( 'twoblock_value' ), 1, 0, fcn );
	assert.strictEqual( out.info, -4, 'info' );
	assert.strictEqual( out.m, 2, 'm' );
});

test( 'dlarre: returns -5 when dlasq2 fails', async function t() {
	const fcn = await baseWithDeps( {
		'../../dlasq2/lib/base.js': failOnCall( dlasq2, 2, 2 )
	});
	const out = run( byName( 'split_all' ), 1, 0, fcn );
	assert.strictEqual( out.info, -5, 'info' );
	assert.strictEqual( out.m, 4, 'm' );
});

test( 'dlarre: returns -6 when dlasq2 returns a negative eigenvalue of a definite representation', async function t() {
	let calls = 0;
	const fcn = await baseWithDeps( {
		'../../dlasq2/lib/base.js': function negate( N, z, strideZ, offsetZ ) {
			const info = dlasq2( N, z, strideZ, offsetZ );
			calls += 1;
			if ( calls === 2 ) {
				// The last eigenvalue: a test that stops at the first entry would miss it
				z[ offsetZ + ( ( N - 1 ) * strideZ ) ] = -z[ offsetZ + ( ( N - 1 ) * strideZ ) ];
			}
			return info;
		}
	});
	const out = run( byName( 'split_all' ), 1, 0, fcn );
	assert.strictEqual( out.info, -6, 'info' );
	assert.strictEqual( out.m, 4, 'm' );
});

test( 'dlarre: N = 0 is a quick return that needs no workspace', function t() {
	const nsplit = new Int32Array( [ 5 ] );
	const m = new Int32Array( [ 5 ] );
	const info = dlarre( 'all', 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, 1e-8, 1e-8, 1e-16, nsplit, new Int32Array( 0 ), 1, 0, m, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 1 ), new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	assert.strictEqual( nsplit[ 0 ], 0, 'nsplit' );
	assert.strictEqual( m[ 0 ], 0, 'm' );
});

test( 'dlarre: throws a TypeError for an invalid range', function t() {
	assert.throws( function throws() {
		dlarre( 'invalid', 2, new Float64Array( 1 ), new Float64Array( 1 ), 1, 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 1e-8, 1e-8, 1e-16, new Int32Array( 1 ), new Int32Array( 2 ), 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 1 ), new Float64Array( 12 ), 1, 0, new Int32Array( 10 ), 1, 0 );
	}, TypeError );
});

test( 'dlarre: throws a RangeError for a negative N', function t() {
	assert.throws( function throws() {
		dlarre( 'all', -1, new Float64Array( 1 ), new Float64Array( 1 ), 1, 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 1e-8, 1e-8, 1e-16, new Int32Array( 1 ), new Int32Array( 2 ), 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 1 ), new Float64Array( 12 ), 1, 0, new Int32Array( 10 ), 1, 0 );
	}, RangeError );
});

test( 'dlarre: throws a RangeError when WORK is shorter than 6*N', function t() {
	assert.throws( function throws() {
		dlarre( 'all', 2, new Float64Array( 1 ), new Float64Array( 1 ), 1, 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 1e-8, 1e-8, 1e-16, new Int32Array( 1 ), new Int32Array( 2 ), 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 1 ), new Float64Array( 12 ), 1, 1, new Int32Array( 10 ), 1, 0 );
	}, RangeError );
});

test( 'dlarre: throws a RangeError when IWORK is shorter than 5*N', function t() {
	assert.throws( function throws() {
		dlarre( 'all', 2, new Float64Array( 1 ), new Float64Array( 1 ), 1, 2, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 1e-8, 1e-8, 1e-16, new Int32Array( 1 ), new Int32Array( 2 ), 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 1 ), new Float64Array( 12 ), 1, 0, new Int32Array( 9 ), 1, 0 );
	}, RangeError );
});
