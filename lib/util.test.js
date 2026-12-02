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
	const z = new Complex128Array( [ 1, 2, 3, 4, 5, 6 ] );
	const c = new Complex64Array( [ 1, 2, 3, 4, 5, 6 ] );
	for ( const off of [ 0, 1, 3 ] ) {
		for ( const [ mine, theirs, x ] of [ [ util.reinterpret, stdReinterpret, z ], [ util.reinterpret64, stdReinterpret64, c ] ] ) {
			const a = mine( x, off );
			const b = theirs( x, off );
			assert.equal( a.constructor, b.constructor );
			assert.equal( a.buffer, b.buffer );
			assert.equal( a.byteOffset, b.byteOffset );
			assert.deepEqual( Array.from( a ), Array.from( b ) );
		}
	}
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
