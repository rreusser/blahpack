/**
* Each helper in lib/util.js against the stdlib module it replaces
* (bin/codemod-local-util.mjs), over values that reach every branch of both.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import stdFormat from '@stdlib/string/format/lib/index.js';
import stdIsLayout from '@stdlib/blas/base/assert/is-layout/lib/index.js';
import stdIsMatrixTriangle from '@stdlib/blas/base/assert/is-matrix-triangle/lib/index.js';
import stdIsTransposeOperation from '@stdlib/blas/base/assert/is-transpose-operation/lib/index.js';
import stdIsOperationSide from '@stdlib/blas/base/assert/is-operation-side/lib/index.js';
import stdIsDiagonalType from '@stdlib/blas/base/assert/is-diagonal-type/lib/index.js';
import stdStride2offset from '@stdlib/strided/base/stride2offset/lib/index.js';
import stdReinterpret from '@stdlib/strided/base/reinterpret-complex128/lib/index.js';
import stdReinterpret64 from '@stdlib/strided/base/reinterpret-complex64/lib/index.js';
import stdShape2strides from '@stdlib/ndarray/base/shape2strides/lib/index.js';
import stdSetNonEnumerableReadOnly from '@stdlib/utils/define-nonenumerable-read-only-property/lib/index.js';
import stdSetReadOnly from '@stdlib/utils/define-read-only-property/lib/index.js';
import stdReal from '@stdlib/complex/float64/real/lib/index.js';
import stdImag from '@stdlib/complex/float64/imag/lib/index.js';
import stdFastMax from '@stdlib/math/base/special/fast/max/lib/index.js';
import stdIsNumber from '@stdlib/assert/is-number/lib/index.js';
import stdIsInteger from '@stdlib/assert/is-integer/lib/index.js';
import stdIsNonNegativeInteger from '@stdlib/assert/is-nonnegative-integer/lib/index.js';
import stdIsBoolean from '@stdlib/assert/is-boolean/lib/index.js';
import stdIsFloat64Array from '@stdlib/assert/is-float64array/lib/index.js';
import stdIsInt32Array from '@stdlib/assert/is-int32array/lib/index.js';
import stdIsComplex128Array from '@stdlib/assert/is-complex128array/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex64Array from '@stdlib/array/complex64/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import * as util from './util.js';
import fs from 'node:fs';
import path from 'node:path';

const VALUES = [ 0, -0, 1, -1, 2.5, -2.5, 3.7, -3.7, 1e21, -1e21, 2147483648, NaN, Infinity, -Infinity, Number.MAX_VALUE, Number.MIN_VALUE, '3', '3.9', '-7', 'abc', '', ' ', true, false, null, void 0, {}, [], [ 1 ], new Number( 4 ), new Boolean( true ), new Float64Array( 2 ), new Int32Array( 2 ), new Complex128Array( 2 ), 'row-major', 'column-major', 'upper', 'lower', 'no-transpose', 'transpose', 'conjugate-transpose', 'left', 'right', 'unit', 'non-unit', 'Upper', 'N' ];

function outcome( fn, ...args ) {
	try {
		return { 'value': fn( ...args ) };
	} catch ( e ) {
		return { 'error': e.constructor.name + ': ' + e.message };
	}
}

function same( a, b, what ) {
	assert.deepEqual( a, b, what );
	if ( typeof a.value === 'number' ) {
		assert.ok( Object.is( a.value, b.value ), `${what}: ${a.value} vs ${b.value}` );
	}
}

test( 'format: %s and %d as @stdlib/string/format', () => {
	for ( const v of VALUES ) {
		for ( const f of [ 'Value: `%d`.', 'Value: `%s`.', '%s and %d', 'no specifiers' ] ) {
			same( outcome( util.format, f, v, v ), outcome( stdFormat, f, v, v ), `format( '${f}', ${String( v )} )` );
		}
	}
	assert.equal( util.format( 'invalid argument. Sixth argument must be greater than or equal to max(1,%d). Value: `%d`.', 3, 2 ), stdFormat( 'invalid argument. Sixth argument must be greater than or equal to max(1,%d). Value: `%d`.', 3, 2 ) );
});

test( 'option asserts as @stdlib/blas/base/assert/*', () => {
	const pairs = [ [ util.isLayout, stdIsLayout ], [ util.isMatrixTriangle, stdIsMatrixTriangle ], [ util.isTransposeOperation, stdIsTransposeOperation ], [ util.isOperationSide, stdIsOperationSide ], [ util.isDiagonalType, stdIsDiagonalType ] ];
	for ( const [ mine, theirs ] of pairs ) {
		for ( const v of VALUES ) {
			same( outcome( mine, v ), outcome( theirs, v ), `${mine.name}( ${String( v )} )` );
		}
	}
});

test( 'stride2offset as @stdlib/strided/base/stride2offset', () => {
	for ( const N of [ 0, 1, 5 ] ) {
		for ( const s of [ -3, -1, 0, 1, 2 ] ) {
			same( outcome( util.stride2offset, N, s ), outcome( stdStride2offset, N, s ), `stride2offset( ${N}, ${s} )` );
		}
	}
});

test( 'reinterpret, reinterpret64 as @stdlib/strided/base/reinterpret-complex128, -complex64', () => {
	// Whole arrays, arrays built on a typed array or an ArrayBuffer, and views that start inside a buffer: offset 0 returns the array's own `_buffer` view, so its buffer, byte offset and length must be the ones the view built from the getters would have.
	const zbuf = new ArrayBuffer( 16 * 8 );
	const cbuf = new ArrayBuffer( 8 * 8 );
	const zs = [ new Complex128Array( [ 1, 2, 3, 4, 5, 6 ] ), new Complex128Array( new Float64Array( [ 1, 2, 3, 4 ] ) ), new Complex128Array( zbuf, 32, 3 ), new Complex128Array( zbuf, 0, 0 ) ];
	const cs = [ new Complex64Array( [ 1, 2, 3, 4, 5, 6 ] ), new Complex64Array( new Float32Array( [ 1, 2, 3, 4 ] ) ), new Complex64Array( cbuf, 16, 3 ), new Complex64Array( cbuf, 0, 0 ) ];
	for ( const [ mine, theirs, xs ] of [ [ util.reinterpret, stdReinterpret, zs ], [ util.reinterpret64, stdReinterpret64, cs ] ] ) {
		for ( const x of xs ) {
			for ( const off of [ 0, 1, 3 ] ) {
				if ( off > x.length ) {
					continue;
				}
				const a = mine( x, off );
				const b = theirs( x, off );
				assert.equal( a.constructor, b.constructor );
				assert.equal( a.buffer, b.buffer );
				assert.equal( a.byteOffset, b.byteOffset );
				assert.equal( a.length, b.length );
				assert.deepEqual( Array.from( a ), Array.from( b ) );
			}
			if ( x.length > 0 ) {
				// Writes through the view reach the array.
				mine( x, 0 )[ 1 ] = 9;
				assert.equal( theirs( x, 0 )[ 1 ], 9 );
			}
		}
	}

	// An object without stdlib's `_buffer` takes the getter path.
	const f = new Float64Array( [ 1, 2, 3, 4 ] );
	const like = { 'buffer': f.buffer, 'byteOffset': 0, 'BYTES_PER_ELEMENT': 16, 'length': 2 };
	assert.deepEqual( Array.from( util.reinterpret( like, 0 ) ), [ 1, 2, 3, 4 ] );
	assert.deepEqual( Array.from( util.reinterpret( like, 1 ) ), [ 3, 4 ] );
});

test( 'shape2strides as @stdlib/ndarray/base/shape2strides', () => {
	for ( const shape of [ [], [ 0 ], [ 3 ], [ 2, 3 ], [ 0, 3 ], [ 2, 3, 4 ] ] ) {
		for ( const order of [ 'row-major', 'column-major' ] ) {
			assert.deepEqual( util.shape2strides( shape, order ), stdShape2strides( shape, order ), `${JSON.stringify( shape )} ${order}` );
		}
	}
});

test( 'setNonEnumerableReadOnly, setReadOnly as @stdlib/utils/define-*', () => {
	for ( const [ mine, theirs ] of [ [ util.setNonEnumerableReadOnly, stdSetNonEnumerableReadOnly ], [ util.setReadOnly, stdSetReadOnly ] ] ) {
		const a = {};
		const b = {};
		mine( a, 'p', 1 );
		theirs( b, 'p', 1 );
		assert.deepEqual( Object.getOwnPropertyDescriptor( a, 'p' ), Object.getOwnPropertyDescriptor( b, 'p' ) );
	}
});

test( 'real, imag as @stdlib/complex/float64/real, imag', () => {
	for ( const z of [ new Complex128( 1, -2 ), new Complex128( -0, NaN ) ] ) {
		assert.ok( Object.is( util.real( z ), stdReal( z ) ) );
		assert.ok( Object.is( util.imag( z ), stdImag( z ) ) );
	}
});

test( 'fastMax as @stdlib/math/base/special/fast/max', () => {
	const xs = [ 0, -0, 1, -1, NaN, Infinity, -Infinity ];
	for ( const x of xs ) {
		for ( const y of xs ) {
			same( outcome( util.fastMax, x, y ), outcome( stdFastMax, x, y ), `fastMax( ${x}, ${y} )` );
		}
	}
});

test( 'type asserts as the .isPrimitive (or plain) stdlib asserts', () => {
	const pairs = [ [ util.isNumber, stdIsNumber.isPrimitive ], [ util.isInteger, stdIsInteger.isPrimitive ], [ util.isNonNegativeInteger, stdIsNonNegativeInteger.isPrimitive ], [ util.isBoolean, stdIsBoolean.isPrimitive ], [ util.isFloat64Array, stdIsFloat64Array ], [ util.isInt32Array, stdIsInt32Array ], [ util.isComplex128Array, stdIsComplex128Array ] ];
	for ( const [ mine, theirs ] of pairs ) {
		for ( const v of VALUES ) {
			same( outcome( mine, v ), outcome( theirs, v ), `${mine.name}( ${String( v )} )` );
		}
	}
});

test( 'isComplex128Array accepts a subclass instance, as stdlib does', () => {
	class Sub extends Complex128Array {}
	const s = new Sub( 2 );
	assert.equal( util.isComplex128Array( s ), stdIsComplex128Array( s ) );
	assert.equal( util.isComplex128Array( s ), true );
	assert.equal( util.isComplex128Array( Object.create( null ) ), stdIsComplex128Array( Object.create( null ) ) );
});

test( 'lib/util.js imports nothing, so a routine\'s bundle does not carry stdlib for it', () => {
	// Every module imports it; one stdlib import here (CommonJS, so a bundler
	// keeps it) put Complex128Array in every routine's bundle: ddot 0.9 KB -> 14 KB.
	const src = fs.readFileSync( path.join( import.meta.dirname, 'util.js' ), 'utf8' );
	assert.deepEqual( src.match( /^import .*$/gm ) || [], [] );
});

// --- log against gfortran (ticket 0172) ---

// test/fixtures/libm_log.jsonl (test/fortran/test_libm_log.f90): per case the bit patterns of x and LOG( x ) as
// gfortran computes it (libm log; NaN for a negative x).
const LOG_CASES = fs.readFileSync( path.join( import.meta.dirname, '..', 'test', 'fixtures', 'libm_log.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	const bits = new BigUint64Array( JSON.parse( line ).b.map( function big( h ) {
		return BigInt( '0x' + h );
	}) );
	return new Float64Array( bits.buffer );
});

// The cases where libm's log is not correctly rounded: x, then the correctly rounded log( x ) (50-digit
// Python decimal `ln`), which util.log returns; libm returns the neighboring double.
const LOG_LIBM_TIES = [
	[ 9170.0, 9.12369256525051 ],
	[ 19143.0, 9.859692392536457 ]
];

test( 'log matches gfortran\'s LOG (libm log) bit for bit, except at the two near ties where libm is not correctly rounded (ticket 0172)', () => {
	let ties = 0;
	let k;
	let v;
	let w;
	assert.equal( LOG_CASES.length, 28525 );
	for ( k = 0; k < LOG_CASES.length; k++ ) {
		v = LOG_CASES[ k ];
		w = util.log( v[ 0 ] );
		if ( v[ 1 ] !== v[ 1 ] ) {
			assert.ok( w !== w, 'case ' + k + ': log( ' + v[ 0 ] + ' ) is NaN' );
			continue;
		}
		if ( !Object.is( w, v[ 1 ] ) ) {
			ties += 1;
			assert.ok( LOG_LIBM_TIES.some( function is( c ) {
				return c[ 0 ] === v[ 0 ] && c[ 1 ] === w;
			}), 'case ' + k + ': LOG( ' + v[ 0 ] + ' ) = ' + v[ 1 ] + ', log gives ' + w );
		}
	}
	assert.equal( ties, LOG_LIBM_TIES.length );
});

test( 'log: returns the correctly rounded value at the libm near ties, and at log( 3 ), which Math.log misses', () => {
	let k;
	for ( k = 0; k < LOG_LIBM_TIES.length; k++ ) {
		assert.equal( util.log( LOG_LIBM_TIES[ k ][ 0 ] ), LOG_LIBM_TIES[ k ][ 1 ] );
	}
	assert.equal( util.log( 3.0 ), 1.0986122886681098 );
});

test( 'log: special values and exact cases', () => {
	assert.equal( util.log( 0.0 ), -Infinity );
	assert.equal( util.log( -0.0 ), -Infinity );
	assert.equal( util.log( Infinity ), Infinity );
	assert.ok( Number.isNaN( util.log( -1.0 ) ) );
	assert.ok( Number.isNaN( util.log( -Infinity ) ) );
	assert.ok( Number.isNaN( util.log( NaN ) ) );
	assert.ok( Object.is( util.log( 1.0 ), 0.0 ) );
	assert.equal( util.log( 2.0 ), 0.6931471805599453 );
	assert.equal( util.log( 5e-324 ), -744.4400719213812 );
	assert.equal( util.log( Number.MAX_VALUE ), 709.782712893384 );
});

// --- hypot and fmaSquare against gfortran (tickets 0149, 0150) ---

// test/fixtures/complex_abs_sqrt.jsonl (test/fortran/test_complex_abs_sqrt.f90): per case the bit patterns of
// x, y, ABS( (x, y) ), and the real and imaginary parts of SQRT( (x, y) ), as gfortran computes them.
const ABS_SQRT_CASES = fs.readFileSync( path.join( import.meta.dirname, '..', 'test', 'fixtures', 'complex_abs_sqrt.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	const bits = new BigUint64Array( JSON.parse( line ).b.map( function big( h ) {
		return BigInt( '0x' + h );
	}) );
	return new Float64Array( bits.buffer );
});

test( 'hypot matches gfortran\'s COMPLEX*16 ABS (libm cabs) bit for bit, special values included (ticket 0150)', () => {
	let k;
	let v;
	assert.equal( ABS_SQRT_CASES.length, 3681 );
	for ( k = 0; k < ABS_SQRT_CASES.length; k++ ) {
		v = ABS_SQRT_CASES[ k ];
		assert.ok( Object.is( util.hypot( v[ 0 ], v[ 1 ] ), v[ 2 ] ), 'case ' + k + ': ABS( (' + v[ 0 ] + ', ' + v[ 1 ] + ') ) = ' + v[ 2 ] + ', hypot gives ' + util.hypot( v[ 0 ], v[ 1 ] ) );
		assert.ok( Object.is( util.hypot( v[ 1 ], v[ 0 ] ), v[ 2 ] ), 'case ' + k + ', arguments swapped' );
	}
});

test( 'hypot: an infinite argument gives Infinity even when the other is NaN (C99 cabs); scaling by 2^j is exact', () => {
	let j;
	assert.equal( util.hypot( NaN, Infinity ), Infinity );
	assert.equal( util.hypot( -Infinity, NaN ), Infinity );
	assert.ok( Number.isNaN( util.hypot( NaN, 0.0 ) ) );
	assert.ok( Number.isNaN( util.hypot( 1.0, NaN ) ) );
	assert.ok( Object.is( util.hypot( -0.0, -0.0 ), 0.0 ) );
	for ( j = -1000; j <= 1000; j += 50 ) {
		assert.equal( util.hypot( ( 2 / 3 ) * ( 2 ** j ), ( 1 / 3 ) * ( 2 ** j ) ), util.hypot( 2 / 3, 1 / 3 ) * ( 2 ** j ), 'j = ' + j );
	}
});

/**
* Returns `u*u + c` rounded once, computed exactly with BigInt: the oracle for `fmaSquare`.
*
* @private
* @param {number} u - number squared
* @param {number} c - nonnegative addend
* @returns {number} rounded result
*/
function exactFmaSquare( u, c ) {
	const dv = new DataView( new ArrayBuffer( 8 ) );
	function split( x ) {
		dv.setFloat64( 0, x );
		const b = dv.getBigUint64( 0 );
		const e = Number( ( b >> 52n ) & 0x7ffn );
		const m = b & 0xfffffffffffffn;
		return ( e === 0 ) ? [ m, -1074 ] : [ m | ( 1n << 52n ), e - 1075 ];
	}
	const [ mu, eu ] = split( Math.abs( u ) );
	const [ mc, ec ] = split( c );
	const e = Math.min( 2 * eu, ec );
	let m = ( ( mu * mu ) << BigInt( ( 2 * eu ) - e ) ) + ( mc << BigInt( ec - e ) );
	let ex = e;
	const shift = m.toString( 2 ).length - 53;
	if ( shift > 0 ) {
		const s = BigInt( shift );
		let q = m >> s;
		const r = m - ( q << s );
		const half = 1n << ( s - 1n );
		if ( r > half || ( r === half && ( q & 1n ) ) ) {
			q += 1n;
		}
		m = q;
		ex += shift;
	}
	return Number( m ) * ( 2 ** ex );
}

test( 'fmaSquare rounds u*u + c once, exact midpoints of its first sum included', () => {
	let seed = 20261208;
	let ties = 0;
	let naive = 0;
	let c;
	let e;
	let t;
	let u;
	let i;
	function rnd() {
		seed = ( seed * 48271 ) % 2147483647;
		return seed / 2147483647;
	}
	for ( i = 0; i < 20000; i++ ) {
		e = Math.floor( 40 * rnd() ) - 20;
		c = ( 1 + rnd() ) * ( 2 ** e );
		if ( i % 2 === 0 ) {
			u = ( 1 + rnd() ) * ( 2 ** ( Math.floor( 40 * rnd() ) - 20 ) );
		} else {
			// u*u rounds to an odd multiple of half a spacing of c: c + u*u is a midpoint, decided by the low part of u*u.
			t = ( ( 2 * Math.floor( rnd() * ( 2 ** Math.floor( 1 + ( 30 * rnd() ) ) ) ) ) + 1 ) * ( 2 ** ( e - 53 ) );
			u = Math.sqrt( t );
			if ( u * u !== t ) {
				continue;
			}
			ties += 1;
		}
		assert.ok( Object.is( util.fmaSquare( u, c ), exactFmaSquare( u, c ) ), 'u = ' + u + ', c = ' + c );
		if ( ( u * u ) + c !== exactFmaSquare( u, c ) ) {
			naive += 1;
		}
	}
	assert.ok( ties > 2000, 'ties reached: ' + ties );

	// The ties are real: rounding twice gets a few hundred of them wrong.
	assert.ok( naive > 200, 'cases where u*u + c rounds differently: ' + naive );
});

test( 'copysign: gfortran SIGN( A, B ) on signed zeros and infinities; every NaN counts as positive (tickets 0153, 0160)', function t() {
	// Each finite and infinite row is gfortran's SIGN( a, b ) as bits, from a driver printing Z16.16 (2026-12-07).
	// A NaN b gives +|a| whatever its sign bit (ticket 0160); gfortran follows the bit, which JavaScript does not keep stable.
	const nan = new Float64Array( new BigUint64Array( [ 0x7ff8000000000000n ] ).buffer )[ 0 ];
	const negNan = new Float64Array( new BigUint64Array( [ 0xfff8000000000000n ] ).buffer )[ 0 ];
	const rows = [
		[ 2.0, 0.0, 2.0 ], [ -2.0, 0.0, 2.0 ], [ 0.0, 0.0, 0.0 ],
		[ 2.0, -0.0, -2.0 ], [ -2.0, -0.0, -2.0 ], [ 0.0, -0.0, -0.0 ],
		[ 2.0, 1.0, 2.0 ], [ -2.0, 1.0, 2.0 ], [ 0.0, 1.0, 0.0 ],
		[ 2.0, -1.0, -2.0 ], [ -2.0, -1.0, -2.0 ], [ 0.0, -1.0, -0.0 ],
		[ 2.0, Infinity, 2.0 ], [ -2.0, Infinity, 2.0 ], [ 0.0, Infinity, 0.0 ],
		[ 2.0, -Infinity, -2.0 ], [ -2.0, -Infinity, -2.0 ], [ 0.0, -Infinity, -0.0 ],
		[ 2.0, nan, 2.0 ], [ -2.0, nan, 2.0 ], [ 0.0, nan, 0.0 ],
		[ 2.0, negNan, 2.0 ], [ -2.0, negNan, 2.0 ], [ 0.0, negNan, 0.0 ]
	];
	for ( const [ a, b, r ] of rows ) {
		assert.ok( Object.is( util.copysign( a, b ), r ), 'copysign( ' + a + ', ' + b + ' ) = ' + r );
	}
});

test( 'copysign: a NaN b gives +|a| however the NaN was made, in optimized code too (ticket 0160)', function t() {
	// V8 does not keep a NaN's sign bit the same between its interpreter and optimized code, so a copysign that read it gave different results once the caller warmed up. Enough calls to optimize it, with NaNs made at run time.
	const bits = new Float64Array( 1 );
	const words = new BigUint64Array( bits.buffer );
	const inf = Number( '1e999' );
	let wrong = 0;
	let i;
	for ( i = 0; i < 100000; i++ ) {
		const k = i % 5;
		let b;
		if ( k === 0 ) {
			b = inf - inf;
		} else if ( k === 1 ) {
			b = 0.0 * inf;
		} else if ( k === 2 ) {
			b = Math.sqrt( -1.0 - ( i % 3 ) );
		} else if ( k === 3 ) {
			b = -( inf - inf );
		} else {
			words[ 0 ] = 0xfff8000000000000n | BigInt( i );
			b = bits[ 0 ];
		}
		if ( !Object.is( util.copysign( -2.0, b ), 2.0 ) || !Object.is( util.copysign( 0.0, b ), 0.0 ) ) {
			wrong += 1;
		}
	}
	assert.equal( wrong, 0, 'calls giving a negative result' );
});

test( 'powi: matches gfortran X**M for an integer variable M bit for bit (libgcc __powidf2), where Math.pow does not', function t() {
	// gfortran -O0 output of `10.0d0**n` (n an INTEGER variable), as raw bits:
	const cases = [
		[ -308, '000730D67819E8D1' ],
		[ -300, '01A56E1FC2F8F355' ],
		[ -60, '3379B604AAACA627' ],
		[ -57, '34191BC08EAC9A40' ],
		[ -42, '37364CFDA3281E38' ],
		[ -37, '3841039D428A8B8E' ],
		[ -23, '3B282DB34012B252' ],
		[ -22, '3B5E392010175EE6' ],
		[ -1, '3FB999999999999A' ],
		[ 0, '3FF0000000000000' ],
		[ 1, '4024000000000000' ],
		[ 22, '4480F0CF064DD592' ],
		[ 23, '44B52D02C7E14AF6' ],
		[ 33, '46C8A6E32246C99D' ],
		[ 37, '479E17B84357691C' ],
		[ 57, '4BC4643E5AE44D14' ],
		[ 59, '4C2FDCA16E04B86E' ],
		[ 300, '7E37E43C880075A0' ],
		[ 308, '7FE1CCF385EBC8A3' ]
	];
	const dv = new DataView( new ArrayBuffer( 8 ) );
	let differs = 0;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		dv.setBigUint64( 0, BigInt( '0x' + cases[ i ][ 1 ] ) );
		const expected = dv.getFloat64( 0 );
		assert.ok( Object.is( util.powi( 10.0, cases[ i ][ 0 ] ), expected ), '10**' + cases[ i ][ 0 ] );
		if ( !Object.is( Math.pow( 10.0, cases[ i ][ 0 ] ), expected ) ) {
			differs += 1;
		}
	}
	assert.ok( differs > 0, 'the table includes powers where Math.pow differs' );
	assert.ok( Object.is( util.powi( -2.0, 3 ), -8.0 ), 'negative base, odd power' );
	assert.ok( Object.is( util.powi( 0.0, -1 ), Infinity ), '0**-1' );
	assert.ok( Number.isNaN( util.powi( 10.0, -Infinity ) ), 'an infinite exponent gives NaN rather than looping' );
	assert.ok( Number.isNaN( util.powi( 10.0, 0.5 ) ), 'a non-integer exponent gives NaN' );
});
