/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import dlarrd from './../lib/index.js';


// FIXTURES //

const fixtures = readFileSync( resolve( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlarrd.jsonl' ), 'utf8' ) // eslint-disable-line max-len
	.trim()
	.split( '\n' )
	.map( function parse( line ) {
		return JSON.parse( line );
	} );

/**
* byName.
*
* @private
* @param {string} name - test case name
* @returns {*} result
*/
function byName( name ) {
	for ( let i = 0; i < fixtures.length; i++ ) {
		if ( fixtures[ i ].name === name ) {
			return fixtures[ i ];
		}
	}
	throw new Error( 'missing fixture: ' + name );
}


// FUNCTIONS //

/**
* buildGers.
*
* @private
* @param {*} d - d
* @param {*} e - e
* @param {*} N - N
* @returns {*} result
*/
function buildGers( d, e, N ) {
	const GERS = new Float64Array( 2 * N );
	let i, tmp;
	if ( N === 1 ) {
		GERS[ 0 ] = d[ 0 ];
		GERS[ 1 ] = d[ 0 ];
		return GERS;
	}
	GERS[ 0 ] = d[ 0 ] - Math.abs( e[ 0 ] );
	GERS[ 1 ] = d[ 0 ] + Math.abs( e[ 0 ] );
	for ( i = 1; i < N - 1; i++ ) {
		tmp = Math.abs( e[ i - 1 ] ) + Math.abs( e[ i ] );
		GERS[ 2 * i ] = d[ i ] - tmp;
		GERS[ 2 * i + 1 ] = d[ i ] + tmp;
	}
	GERS[ 2 * (N - 1) ] = d[ N - 1 ] - Math.abs( e[ N - 2 ] );
	GERS[ 2 * (N - 1) + 1 ] = d[ N - 1 ] + Math.abs( e[ N - 2 ] );
	return GERS;
}

/**
* buildGersMultiBlock.
*
* @private
* @param {*} d - d
* @param {*} e - e
* @param {*} blockBounds - blockBounds
* @returns {*} result
*/
function buildGersMultiBlock( d, e, blockBounds ) {
	const N = d.length;
	const GERS = new Float64Array( 2 * N );
	let bi, first, last, i, tmp;
	for ( bi = 0; bi < blockBounds.length; bi++ ) {
		first = ( bi === 0 ) ? 0 : blockBounds[ bi - 1 ];
		last = blockBounds[ bi ] - 1;
		if ( first === last ) {
			GERS[ 2 * first ] = d[ first ];
			GERS[ 2 * first + 1 ] = d[ first ];
			continue;
		}
		GERS[ 2 * first ] = d[ first ] - Math.abs( e[ first ] );
		GERS[ 2 * first + 1 ] = d[ first ] + Math.abs( e[ first ] );
		for ( i = first + 1; i < last; i++ ) {
			tmp = Math.abs( e[ i - 1 ] ) + Math.abs( e[ i ] );
			GERS[ 2 * i ] = d[ i ] - tmp;
			GERS[ 2 * i + 1 ] = d[ i ] + tmp;
		}
		GERS[ 2 * last ] = d[ last ] - Math.abs( e[ last - 1 ] );
		GERS[ 2 * last + 1 ] = d[ last ] + Math.abs( e[ last - 1 ] );
	}
	return GERS;
}

const SAFEMN = 2.2250738585072014e-308;
const EPS = 2.220446049250313e-16;
const PIVMIN = SAFEMN;
const RELTOL = EPS * 4.0;


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlarrd, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof dlarrd.strided, 'function', 'has strided method' );
});

test( "range='all' order='entire', 5x5", function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 5;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 4 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'all', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len

	const expected = byName( 'range_all_order_entire' );
	assert.strictEqual( res, expected.info, 'info' );
	assert.strictEqual( m[ 0 ], expected.m, 'm' );
	for ( i = 0; i < m[ 0 ]; i++ ) {
		assert.ok( Object.is( w[ i ], expected.w[ i ] ), 'w[' + i + '] ' + w[ i ] + ' vs ' + expected.w[ i ] ); // eslint-disable-line max-len
		assert.strictEqual( IBLOCK[ i ], expected.iblock[ i ] - 1, 'iblock[' + i + ']' );
		assert.strictEqual( INDEXW[ i ], expected.indexw[ i ] - 1, 'indexw[' + i + ']' );
	}
});

test( "range='index', 5x5, il=1, iu=3 (0-based)", function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 5;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 4 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'index', 'entire', N, 0.0, 0.0, 1, 3, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len

	const expected = byName( 'range_index_2_4' );
	assert.strictEqual( res, expected.info, 'info' );
	assert.strictEqual( m[ 0 ], expected.m, 'm' );
	for ( i = 0; i < m[ 0 ]; i++ ) {
		assert.ok( Object.is( w[ i ], expected.w[ i ] ), 'w[' + i + ']' );
	}
	assert.ok( Object.is( wl[ 0 ], expected.wl ), 'wl' );
	assert.ok( Object.is( wu[ 0 ], expected.wu ), 'wu' );
});

test( "range='value', 5x5, vl=-2, vu=3", function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 5;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 4 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'value', 'entire', N, -2.0, 3.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len

	const expected = byName( 'range_value_neg2_3' );
	assert.strictEqual( res, expected.info, 'info' );
	assert.strictEqual( m[ 0 ], expected.m, 'm' );
	for ( i = 0; i < m[ 0 ]; i++ ) {
		assert.ok( Object.is( w[ i ], expected.w[ i ] ), 'w[' + i + ']' );
	}
});

test( 'N=1', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 1;
	const d = new Float64Array( [ 3.5 ] );
	const e = new Float64Array( [ 0.0 ] );
	const E2 = new Float64Array( [ 0.0 ] );
	const GERS = new Float64Array( [ 3.5, 3.5 ] );
	const ISPLIT = new Int32Array( [ 0 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'all', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len

	const expected = byName( 'n1' );
	assert.strictEqual( res, expected.info, 'info' );
	assert.strictEqual( m[ 0 ], expected.m, 'm' );
	assert.ok( Object.is( w[ 0 ], expected.w[ 0 ] ), 'w[0]' );

	// 0-based output: the reference writes IBLOCK(1) = INDEXW(1) = 1.
	assert.strictEqual( IBLOCK[ 0 ], 0, 'IBLOCK[0] is 0-based' );
	assert.strictEqual( INDEXW[ 0 ], 0, 'INDEXW[0] is 0-based' );
});

test( 'two blocks, all, entire order', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 6;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0, -2.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 0.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGersMultiBlock( d, e, [ 3, 6 ] );
	const ISPLIT = new Int32Array( [ 2, 5 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'all', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 2, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len

	const expected = byName( 'two_blocks_all' );
	assert.strictEqual( res, expected.info, 'info' );
	assert.strictEqual( m[ 0 ], expected.m, 'm' );
	for ( i = 0; i < m[ 0 ]; i++ ) {
		assert.ok( Object.is( w[ i ], expected.w[ i ] ), 'w[' + i + ']' );
		assert.strictEqual( IBLOCK[ i ], expected.iblock[ i ] - 1, 'iblock[' + i + ']' );
	}
});

test( 'two blocks, all, block order: 0-based ISPLIT in, 0-based IBLOCK and INDEXW out (reference minus one)', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 6;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0, -2.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 0.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGersMultiBlock( d, e, [ 3, 6 ] );
	const ISPLIT = new Int32Array( [ 2, 5 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'all', 'block', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 2, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len

	const expected = byName( 'two_blocks_block_order' );
	assert.strictEqual( res, expected.info, 'info' );
	assert.strictEqual( m[ 0 ], expected.m, 'm' );
	for ( i = 0; i < m[ 0 ]; i++ ) {
		assert.ok( Object.is( w[ i ], expected.w[ i ] ), 'w[' + i + '] ' + w[ i ] + ' vs ' + expected.w[ i ] ); // eslint-disable-line max-len
		assert.strictEqual( IBLOCK[ i ], expected.iblock[ i ] - 1, 'iblock[' + i + ']' );
	}

	// 0-based output: the reference's IBLOCK = 1 1 1 2 2 2 and INDEXW = 1 2 3 1 2 3 become:
	assert.deepStrictEqual( Array.from( IBLOCK ), [ 0, 0, 0, 1, 1, 1 ], '0-based IBLOCK' );
	assert.deepStrictEqual( Array.from( INDEXW ), [ 0, 1, 2, 0, 1, 2 ], '0-based INDEXW' );
});

test( 'invalid range throws TypeError', function t() {
	const N = 2;
	const d = new Float64Array( [ 1.0, 2.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	const E2 = new Float64Array( [ 0.25, 0.0 ] );
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 1 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		const wl = new Float64Array( 1 );
		const wu = new Float64Array( 1 );
		dlarrd.strided( 'bogus', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'invalid order throws TypeError', function t() {
	const N = 2;
	const d = new Float64Array( [ 1.0, 2.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	const E2 = new Float64Array( [ 0.25, 0.0 ] );
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 1 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		const wl = new Float64Array( 1 );
		const wu = new Float64Array( 1 );
		dlarrd.strided( 'all', 'bogus', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'vl>=vu for range=value returns info=-5', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 2;
	const d = new Float64Array( [ 1.0, 2.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	const E2 = new Float64Array( [ 0.25, 0.0 ] );
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 1 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	const res = dlarrd.strided( 'value', 'entire', N, 3.0, 1.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( res, -5, 'info=-5' );
});

test( 'bad il (il = -1, 0-based) returns info=-6', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 2;
	const d = new Float64Array( [ 1.0, 2.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	const E2 = new Float64Array( [ 0.25, 0.0 ] );
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 1 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	const res = dlarrd.strided( 'index', 'entire', N, 0.0, 0.0, -1, 1, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( res, -6, 'info=-6' );
});

test( 'bad iu (iu = N, 0-based) returns info=-7', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 2;
	const d = new Float64Array( [ 1.0, 2.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	const E2 = new Float64Array( [ 0.25, 0.0 ] );
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 1 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	const res = dlarrd.strided( 'index', 'entire', N, 0.0, 0.0, 0, 2, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( res, -7, 'info=-7' );
});

test( 'N<=0 quick return', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 0;
	const d = new Float64Array( 0 );
	const e = new Float64Array( 0 );
	const E2 = new Float64Array( 0 );
	const GERS = new Float64Array( 0 );
	const ISPLIT = new Int32Array( 0 );
	const w = new Float64Array( 0 );
	const WERR = new Float64Array( 0 );
	const IBLOCK = new Int32Array( 0 );
	const INDEXW = new Int32Array( 0 );
	const res = dlarrd.strided( 'all', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 0, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( res, 0, 'info=0' );
	assert.strictEqual( m[ 0 ], 0, 'm=0' );
});

test( 'default (main) wrapper throws on invalid order', function t() {
	const N = 2;
	const d = new Float64Array( [ 1.0, 2.0 ] );
	const e = new Float64Array( [ 0.5, 0.0 ] );
	const E2 = new Float64Array( [ 0.25, 0.0 ] );
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 1 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		const wl = new Float64Array( 1 );
		const wu = new Float64Array( 1 );
		dlarrd( 'all', 'bogus', N, 0.0, 0.0, 0, 0, GERS, 1, RELTOL, d, 1, e, 1, E2, 1, PIVMIN, 1, ISPLIT, 1, m, w, 1, WERR, 1, wl, wu, IBLOCK, 1, INDEXW, 1, null, null ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'default (main) wrapper throws on negative N', function t() {
	const d = new Float64Array( 1 );
	const e = new Float64Array( 1 );
	const E2 = new Float64Array( 1 );
	const GERS = new Float64Array( 2 );
	const ISPLIT = new Int32Array( 1 );
	const w = new Float64Array( 1 );
	const WERR = new Float64Array( 1 );
	const IBLOCK = new Int32Array( 1 );
	const INDEXW = new Int32Array( 1 );
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		const wl = new Float64Array( 1 );
		const wu = new Float64Array( 1 );
		dlarrd( 'all', 'entire', -1, 0.0, 0.0, 0, 0, GERS, 1, RELTOL, d, 1, e, 1, E2, 1, PIVMIN, 1, ISPLIT, 1, m, w, 1, WERR, 1, wl, wu, IBLOCK, 1, INDEXW, 1, null, null ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'default (main) wrapper returns object', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 5;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 4 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd( 'all', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, RELTOL, d, 1, e, 1, E2, 1, PIVMIN, 1, ISPLIT, 1, m, w, 1, WERR, 1, wl, wu, IBLOCK, 1, INDEXW, 1, null, null ); // eslint-disable-line max-len
	assert.strictEqual( res, 0, 'info' );
	assert.strictEqual( m[ 0 ], 5, 'm' );
});

test( 'strided wrapper matches base with offsets', function t() {
	const m = new Int32Array( 1 );
	const wl = new Float64Array( 1 );
	const wu = new Float64Array( 1 );
	const N = 5;
	const d = new Float64Array( [ 2.0, -1.0, 3.0, 0.5, 4.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 0.0 ] );
	const E2 = new Float64Array( N );
	let i;
	for ( i = 0; i < N; i++ ) {
		E2[ i ] = e[ i ] * e[ i ];
	}
	const GERS = buildGers( d, e, N );
	const ISPLIT = new Int32Array( [ 4 ] );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );

	const res = dlarrd.strided( 'all', 'entire', N, 0.0, 0.0, 0, 0, GERS, 1, 0, RELTOL, d, 1, 0, e, 1, 0, E2, 1, 0, PIVMIN, 1, ISPLIT, 1, 0, m, w, 1, 0, WERR, 1, 0, wl, wu, IBLOCK, 1, 0, INDEXW, 1, 0, new Float64Array( Math.max( 1, 4 * N ) ), 1, 0, new Int32Array( Math.max( 1, 3 * N ) ), 1, 0 ); // eslint-disable-line max-len
	const expected = byName( 'range_all_order_entire' );
	assert.strictEqual( res, expected.info );
	assert.strictEqual( m[ 0 ], expected.m );
	for ( i = 0; i < m[ 0 ]; i++ ) {
		assert.ok( Object.is( w[ i ], expected.w[ i ] ) );
	}
});
