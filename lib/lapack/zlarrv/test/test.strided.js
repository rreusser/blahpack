/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines, max-lines-per-function */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarrv from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';


// FIXTURES //

// Each case runs DLARRE on a tridiagonal matrix exactly as ZSTEMR does, records DLARRE's outputs (the inputs ZLARRV sees: `*_in`, `isplit`, `iblock`, `indexw`, `gers`, `pivmin`, `vl`, `vu`), then ZLARRV's outputs. Every output is compared bit for bit: the eigenvalues of these matrices are clustered, but the algorithm is deterministic, so no last-bit freedom is needed.
const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zlarrv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Returns a test case from the fixture data.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case
*/
function findCase( name ) {
	const tc = fixture.find( function find( t ) {
		return t.name === name;
	});
	if ( !tc ) {
		throw new Error( 'missing fixture case: ' + name );
	}
	return tc;
}

/**
* Returns a copy of an array with `1` subtracted from each element (1-based to 0-based indices).
*
* @private
* @param {Array<integer>} arr - 1-based indices
* @returns {Array<integer>} 0-based indices
*/
function minus1( arr ) {
	return arr.map( function sub( v ) {
		return v - 1;
	});
}

/**
* Places `values` into a new Float64Array of length `pad + stride*(values.length-1) + 1 + pad`, at offset `pad` with stride `stride`, and fills the other slots with `fill`.
*
* @private
* @param {Array<number>} values - values
* @param {integer} stride - positive stride
* @param {integer} pad - offset (and trailing padding)
* @param {number} fill - fill value for unused slots
* @param {Function} Ctor - typed array constructor
* @returns {TypedArray} strided array
*/
function place( values, stride, pad, fill, Ctor ) {
	const n = values.length;
	const out = new Ctor( pad + ( stride * Math.max( n - 1, 0 ) ) + 1 + pad );
	let i;
	out.fill( fill );
	for ( i = 0; i < n; i++ ) {
		out[ pad + ( i * stride ) ] = values[ i ];
	}
	return out;
}

/**
* Gathers `n` elements of a strided array.
*
* @private
* @param {TypedArray} x - array
* @param {integer} n - number of elements
* @param {integer} stride - stride
* @param {integer} offset - offset
* @returns {Array<number>} elements
*/
function gather( x, n, stride, offset ) {
	const out = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		out.push( x[ offset + ( i * stride ) ] );
	}
	return out;
}

/**
* Returns the 0-based block numbers of a case, extended to length `N` with the last block's number, so that reading past `IBLOCK[M-1]` would find the same block.
*
* @private
* @param {Object} tc - fixture case
* @returns {Array<integer>} block numbers
*/
function blockTail( tc ) {
	const out = minus1( tc.iblock );
	while ( out.length < tc.n ) {
		out.push( out[ tc.m - 1 ] );
	}
	return out;
}

/**
* Runs `zlarrv` on a fixture case with a given storage layout and returns the outputs in the fixture's (column-major, contiguous) form.
*
* @private
* @param {Object} tc - fixture case
* @param {Object} layout - layout: `s` (vector stride), `o` (vector offset), `zs1`, `zs2`, `oz` (matrix strides and offset, complex elements), `ldz` rows of the allocation
* @returns {Object} outputs
*/
function run( tc, layout ) {
	const s = layout.s;
	const o = layout.o;
	const n = tc.n;
	const m = tc.m;
	const d = place( tc.d_in, s, o, NaN, Float64Array );
	const l = place( tc.l_in, s, o, NaN, Float64Array );
	const ISPLIT = place( minus1( tc.isplit ), s, o, -9, Int32Array );
	const w = place( tc.w_in, s, o, NaN, Float64Array );
	const WERR = place( tc.werr_in, s, o, NaN, Float64Array );
	const WGAP = place( tc.wgap_in, s, o, NaN, Float64Array );
	const IBLOCK = place( blockTail( tc ), s, o, -9, Int32Array );
	const INDEXW = place( minus1( tc.indexw ), s, o, -9, Int32Array );
	const GERS = place( tc.gers, s, o, NaN, Float64Array );
	const ISUPPZ = place( new Array( 2 * m ).fill( -1 ), s, o, -9, Int32Array );
	const Z = new Complex128Array( layout.oz + ( layout.zlen( n, m ) ) );
	const Zv = reinterpret( Z, 0 );
	const WORK = new Float64Array( o + ( 12 * n * s ) + 1 ).fill( NaN ); // one guard slot past the 12*N workspace
	const IWORK = new Int32Array( o + ( 7 * n * s ) + 1 ).fill( 3 ); // one guard slot past the 7*N workspace
	const inside = new Set();
	const z = [];
	let outside;
	let info;
	let iz;
	let i;
	let j;

	Zv.fill( NaN );
	for ( j = 0; j < m; j++ ) {
		for ( i = 0; i < n; i++ ) {
			iz = 2 * ( layout.oz + ( i * layout.zs1 ) + ( j * layout.zs2 ) );
			Zv[ iz ] = 99.0;
			Zv[ iz + 1 ] = -99.0;
		}
	}
	info = zlarrv( n, tc.vl, tc.vu, d, s, o, l, s, o, tc.pivmin, ISPLIT, s, o, m, tc.dol - 1, tc.dou - 1, 1.0e-3, tc.rtol1, tc.rtol2, w, s, o, WERR, s, o, WGAP, s, o, IBLOCK, s, o, INDEXW, s, o, GERS, s, o, Z, layout.zs1, layout.zs2, layout.oz, ISUPPZ, s, o, WORK, s, o, IWORK, s, o );
	for ( j = 0; j < m; j++ ) {
		for ( i = 0; i < n; i++ ) {
			iz = 2 * ( layout.oz + ( i * layout.zs1 ) + ( j * layout.zs2 ) );
			z.push( Zv[ iz ], Zv[ iz + 1 ] );
			inside.add( iz );
		}
	}
	outside = 0;
	for ( i = 0; i < Zv.length; i += 2 ) {
		if ( !inside.has( i ) && ( !Number.isNaN( Zv[ i ] ) || !Number.isNaN( Zv[ i + 1 ] ) ) ) {
			outside += 1;
		}
	}
	return {
		'info': info,
		'outside': outside,
		'workGuard': WORK[ o + ( 12 * n * s ) ],
		'iworkGuard': IWORK[ o + ( 7 * n * s ) ],
		'z': z,
		'isuppz': gather( ISUPPZ, 2 * m, s, o ),
		'w': gather( w, m, s, o ),
		'werr': gather( WERR, m, s, o ),
		'wgap': gather( WGAP, m, s, o ),
		'd': gather( d, n, s, o ),
		'l': gather( l, n, s, o ),
		'Z': Z
	};
}

/**
* Asserts that doubles equal a fixture's values: bit for bit (the sign of a zero included) in the reference-exact mode, by value otherwise. The eigenvectors' imaginary parts are zeros whose sign comes from `zlar1v`'s mixed real-by-complex products, which only the reference-exact mode reproduces (ticket 0152).
*
* @private
* @param {Array<number>} actual - actual values
* @param {Array<number>} expected - expected values
* @param {string} msg - message
*/
function assertValues( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		if ( EXACT ) {
			assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
		} else {
			assert.ok( actual[ i ] === expected[ i ], msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
		}
	}
}

/**
* Asserts that outputs match a fixture case bit for bit.
*
* @private
* @param {Object} out - outputs of `run`
* @param {Object} tc - fixture case
*/
function assertMatches( out, tc ) {
	assert.equal( out.info, tc.info, 'info' );
	assert.equal( out.outside, 0, 'elements of Z outside the N-by-M matrix written' );
	assert.ok( Number.isNaN( out.workGuard ), 'WORK written past its 12*N entries' );
	assert.equal( out.iworkGuard, 3, 'IWORK written past its 7*N entries' );
	assertValues( out.z, tc.z, 'z' );
	assert.deepEqual( out.isuppz, minus1( tc.isuppz ), 'isuppz' );
	assert.deepEqual( out.w, tc.w, 'w' );
	assert.deepEqual( out.werr, tc.werr, 'werr' );
	assert.deepEqual( out.wgap, tc.wgap, 'wgap' );
	assert.deepEqual( out.d, tc.d, 'd' );
	assert.deepEqual( out.l, tc.l, 'l' );
}

/**
* Returns the number of complex elements a column-major `N`-by-`M` matrix with leading dimension `ldz` spans.
*
* @private
* @param {integer} ldz - leading dimension
* @returns {Function} length function
*/
function colMajorLength( ldz ) {
	return function len( n, m ) {
		return ( ldz * Math.max( m, 1 ) ) + 1;
	};
}

const CONTIGUOUS = {
	's': 1,
	'o': 0,
	'zs1': 1,
	'zs2': 0, // set per case
	'oz': 0,
	'zlen': null
};

/**
* Returns the contiguous column-major layout for a case.
*
* @private
* @param {Object} tc - fixture case
* @returns {Object} layout
*/
function contiguous( tc ) {
	const out = Object.assign( {}, CONTIGUOUS );
	out.zs2 = tc.n;
	out.zlen = colMajorLength( tc.n );
	return out;
}


// TESTS //

test( 'zlarrv is a function', function t() {
	assert.equal( typeof zlarrv, 'function' );
});

for ( const tc of fixture ) {
	test( 'zlarrv: ' + tc.name + ' matches the reference bit for bit', function t() {
		const out = run( tc, contiguous( tc ) );
		assertMatches( out, tc );
	});
}

test( 'zlarrv: honors strides and offsets of every array and writes nothing outside Z and the workspaces', function t() {
	const names = [ 'wilk21', 'glued_w7_dol4_dou9', 'n9_split', 'wilk21_dol3_dou10', 'support_shrinks_last_row' ];
	let tc;
	let i;
	for ( i = 0; i < names.length; i++ ) {
		tc = findCase( names[ i ] );

		// Padded column-major Z with an offset, strided vectors:
		assertMatches( run( tc, {
			's': 2,
			'o': 3,
			'zs1': 1,
			'zs2': tc.n + 3,
			'oz': ( 2 * ( tc.n + 3 ) ) + 5,
			'zlen': function len( n, m ) {
				return ( ( tc.n + 3 ) * ( m + 2 ) ) + 1;
			}
		}), tc );

		// Row-major Z:
		assertMatches( run( tc, {
			's': 3,
			'o': 1,
			'zs1': tc.m + 2,
			'zs2': 1,
			'oz': 3,
			'zlen': function len( n ) {
				return ( n * ( tc.m + 2 ) ) + 1;
			}
		}), tc );
	}
});

test( 'zlarrv: eigenvectors have zero imaginary parts and unit norm (wilk21)', function t() {
	const tc = findCase( 'wilk21' );
	const out = run( tc, contiguous( tc ) );
	let nrm;
	let i;
	let j;
	for ( j = 0; j < tc.m; j++ ) {
		nrm = 0.0;
		for ( i = 0; i < tc.n; i++ ) {
			assert.ok( out.z[ ( 2 * ( ( j * tc.n ) + i ) ) + 1 ] === 0.0, 'imaginary part' );
			nrm += out.z[ 2 * ( ( j * tc.n ) + i ) ] ** 2;
		}
		assert.ok( Math.abs( nrm - 1.0 ) < 1e-14, 'column ' + j + ' norm' );
	}
});

test( 'zlarrv: subset (dol, dou) leaves the columns outside dol-1..dou+1 untouched', function t() {
	const tc = findCase( 'wilk21_dol3_dou10' );
	const out = run( tc, contiguous( tc ) );
	let i;
	let j;

	// Columns 1 (0-based 0) and 12..21 (0-based 11..20) are outside ZUSEDL..ZUSEDU = 2..11:
	for ( j = 0; j < tc.m; j++ ) {
		if ( j >= 1 && j <= 10 ) {
			continue;
		}
		for ( i = 0; i < tc.n; i++ ) {
			assert.equal( out.z[ 2 * ( ( j * tc.n ) + i ) ], 99.0 );
			assert.equal( out.z[ ( 2 * ( ( j * tc.n ) + i ) ) + 1 ], -99.0 );
		}
	}
});

test( 'zlarrv: N = 0 returns 0 and touches nothing', function t() {
	const Z = new Complex128Array( 1 );
	const ISUPPZ = new Int32Array( 2 ).fill( -7 );
	const info = zlarrv( 0, 0.0, 1.0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, 0.0, new Int32Array( 0 ), 1, 0, 1, 0, 0, 1.0e-3, 1e-8, 1e-10, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Int32Array( 1 ), 1, 0, new Float64Array( 0 ), 1, 0, Z, 1, 1, 0, ISUPPZ, 1, 0, new Float64Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0 );
	assert.equal( info, 0 );
	assert.deepEqual( Array.from( ISUPPZ ), [ -7, -7 ] );
});

test( 'zlarrv: M = 0 returns 0 and touches nothing', function t() {
	const tc = findCase( 'n6_all' );
	const Z = new Complex128Array( 36 );
	const Zv = reinterpret( Z, 0 );
	const WORK = new Float64Array( 72 ).fill( 5.0 );
	const info = zlarrv( 6, tc.vl, tc.vu, new Float64Array( tc.d_in ), 1, 0, new Float64Array( tc.l_in ), 1, 0, tc.pivmin, new Int32Array( minus1( tc.isplit ) ), 1, 0, 0, 0, -1, 1.0e-3, tc.rtol1, tc.rtol2, new Float64Array( 6 ), 1, 0, new Float64Array( 6 ), 1, 0, new Float64Array( 6 ), 1, 0, new Int32Array( 6 ), 1, 0, new Int32Array( 6 ), 1, 0, new Float64Array( tc.gers ), 1, 0, Z, 1, 6, 0, new Int32Array( 12 ), 1, 0, WORK, 1, 0, new Int32Array( 42 ), 1, 0 );
	assert.equal( info, 0 );
	assert.equal( WORK[ 0 ], 5.0 );
	assert.equal( Zv[ 0 ], 0.0 );
});

test( 'zlarrv: throws a RangeError for a missing or short WORK or IWORK', function t() {
	const tc = findCase( 'n6_all' );

	/**
	* Calls the routine with the given workspaces.
	*
	* @private
	* @param {(Float64Array|null)} WORK - real workspace
	* @param {(Int32Array|null)} IWORK - integer workspace
	* @returns {integer} status code
	*/
	function call( WORK, IWORK ) {
		return zlarrv( 6, tc.vl, tc.vu, new Float64Array( tc.d_in ), 1, 0, new Float64Array( tc.l_in ), 1, 0, tc.pivmin, new Int32Array( minus1( tc.isplit ) ), 1, 0, tc.m, 0, tc.m - 1, 1.0e-3, tc.rtol1, tc.rtol2, new Float64Array( tc.w_in ), 1, 0, new Float64Array( tc.werr_in ), 1, 0, new Float64Array( tc.wgap_in ), 1, 0, new Int32Array( minus1( tc.iblock ) ), 1, 0, new Int32Array( minus1( tc.indexw ) ), 1, 0, new Float64Array( tc.gers ), 1, 0, new Complex128Array( 36 ), 1, 6, 0, new Int32Array( 2 * tc.m ), 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	}
	assert.throws( function f() {
		call( null, new Int32Array( 42 ) );
	}, RangeError );
	assert.throws( function f() {
		call( new Float64Array( 71 ), new Int32Array( 42 ) );
	}, RangeError );
	assert.throws( function f() {
		call( new Float64Array( 72 ), null );
	}, RangeError );
	assert.throws( function f() {
		call( new Float64Array( 72 ), new Int32Array( 41 ) );
	}, RangeError );
	assert.equal( call( new Float64Array( 72 ), new Int32Array( 42 ) ), 0 );
});
