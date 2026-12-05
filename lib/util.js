/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Small helpers the modules share, in place of the stdlib modules they
* replace (bin/codemod-local-util.mjs). Each one behaves as the stdlib module
* it replaces does, on every input; the stdlib module is named above it.
*/

// VARIABLES //

const LAYOUTS = [ 'row-major', 'column-major' ];
const MATRIX_TRIANGLES = [ 'upper', 'lower' ];
const TRANSPOSE_OPERATIONS = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
const OPERATION_SIDES = [ 'left', 'right' ];
const DIAGONAL_TYPES = [ 'non-unit', 'unit' ];

// `hypot` takes the unscaled square root for squared moduli above 2^-968 (see its notes).
const HYPOT_SMALL = 4.008336720017946e-292;

// Exact rescaling factors `hypot` applies outside that range (2^600 and 2^-600).
const HYPOT_UP = 4.149515568880993e+180;
const HYPOT_DOWN = 2.409919865102884e-181;


// FUNCTIONS //

/**
* Formats an integer as stdlib's `%d` does: `parseInt` of the value; a value
* that is a number but not finite (NaN, ±Infinity) prints as 0, and anything
* else that does not parse throws.
*
* @private
* @param {*} value - value
* @throws {Error} must parse as an integer, or be a number
* @returns {string} decimal integer
*/
function formatInteger( value ) {
	let i = parseInt( value, 10 );
	if ( !isFinite( i ) ) {
		if ( typeof value !== 'number' && !( value instanceof Number ) ) {
			throw new Error( 'invalid integer. Value: ' + value );
		}
		i = 0;
	}
	return ( i < 0 ) ? '-' + String( -i ) : String( i );
}


// MAIN //

/**
* Formats a string: each `%s` is replaced by the next argument as a string and
* each `%d` by the next argument as an integer, as `@stdlib/string/format`
* does for those two specifiers (the only ones the modules use).
*
* @param {string} str - format string
* @param {...*} args - values
* @returns {string} formatted string
*
* @example
* var s = format( 'invalid argument. Value: `%d`.', 3.7 );
* // returns 'invalid argument. Value: `3`.'
*/
function format( str, ...args ) {
	let k = 0;
	return str.replace( /%([sd])/g, ( m, spec ) => {
		const v = args[ k ];
		k += 1;
		return ( spec === 's' ) ? String( v ) : formatInteger( v );
	} );
}

/**
* Tests whether a value is a storage layout (`@stdlib/blas/base/assert/is-layout`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isLayout( v ) {
	return LAYOUTS.indexOf( v ) >= 0;
}

/**
* Tests whether a value is a matrix triangle (`@stdlib/blas/base/assert/is-matrix-triangle`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isMatrixTriangle( v ) {
	return MATRIX_TRIANGLES.indexOf( v ) >= 0;
}

/**
* Tests whether a value is a transpose operation (`@stdlib/blas/base/assert/is-transpose-operation`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isTransposeOperation( v ) {
	return TRANSPOSE_OPERATIONS.indexOf( v ) >= 0;
}

/**
* Tests whether a value is an operation side (`@stdlib/blas/base/assert/is-operation-side`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isOperationSide( v ) {
	return OPERATION_SIDES.indexOf( v ) >= 0;
}

/**
* Tests whether a value is a diagonal type (`@stdlib/blas/base/assert/is-diagonal-type`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isDiagonalType( v ) {
	return DIAGONAL_TYPES.indexOf( v ) >= 0;
}

/**
* Returns the index of the first element of a strided vector of `N` elements
* (`@stdlib/strided/base/stride2offset`).
*
* @param {NonNegativeInteger} N - number of elements
* @param {integer} stride - stride
* @returns {NonNegativeInteger} offset
*/
function stride2offset( N, stride ) {
	if ( stride > 0 ) {
		return 0;
	}
	return ( 1 - N ) * stride;
}

/**
* Returns a Float64Array view of a Complex128Array, starting at complex element
* `offset` (`@stdlib/strided/base/reinterpret-complex128`).
*
* @param {Complex128Array} x - complex array
* @param {NonNegativeInteger} offset - starting complex element
* @returns {Float64Array} interleaved real and imaginary parts
*/
function reinterpret( x, offset ) {
	return new Float64Array( x.buffer, x.byteOffset + ( x.BYTES_PER_ELEMENT * offset ), 2 * ( x.length - offset ) );
}

/**
* Returns a Float32Array view of a Complex64Array, starting at complex element
* `offset` (`@stdlib/strided/base/reinterpret-complex64`).
*
* @param {Complex64Array} x - complex array
* @param {NonNegativeInteger} offset - starting complex element
* @returns {Float32Array} interleaved real and imaginary parts
*/
function reinterpret64( x, offset ) {
	return new Float32Array( x.buffer, x.byteOffset + ( x.BYTES_PER_ELEMENT * offset ), 2 * ( x.length - offset ) );
}

/**
* Returns the strides of a contiguous array of a given shape
* (`@stdlib/ndarray/base/shape2strides`).
*
* @param {Array<integer>} shape - shape
* @param {string} order - `'column-major'`, or else row-major
* @returns {Array<integer>} strides
*/
function shape2strides( shape, order ) {
	const out = [];
	let s = 1;
	if ( order === 'column-major' ) {
		for ( let i = 0; i < shape.length; i++ ) {
			out.push( s );
			s *= shape[ i ];
		}
		return out;
	}
	for ( let i = 0; i < shape.length; i++ ) {
		out.push( 0 );
	}
	for ( let i = shape.length - 1; i >= 0; i-- ) {
		out[ i ] = s;
		s *= shape[ i ];
	}
	return out;
}

/**
* Defines a non-enumerable, read-only property
* (`@stdlib/utils/define-nonenumerable-read-only-property`).
*
* @param {Object} obj - object
* @param {(string|symbol)} prop - property name
* @param {*} value - value
*/
function setNonEnumerableReadOnly( obj, prop, value ) {
	Object.defineProperty( obj, prop, {
		'configurable': false,
		'enumerable': false,
		'writable': false,
		'value': value
	} );
}

/**
* Defines an enumerable, read-only property (`@stdlib/utils/define-read-only-property`).
*
* @param {Object} obj - object
* @param {(string|symbol)} prop - property name
* @param {*} value - value
*/
function setReadOnly( obj, prop, value ) {
	Object.defineProperty( obj, prop, {
		'configurable': false,
		'enumerable': true,
		'writable': false,
		'value': value
	} );
}

/**
* Returns the real part of a complex number (`@stdlib/complex/float64/real`).
*
* @param {Complex128} z - complex number
* @returns {number} real part
*/
function real( z ) {
	return z.re;
}

/**
* Returns the imaginary part of a complex number (`@stdlib/complex/float64/imag`).
*
* @param {Complex128} z - complex number
* @returns {number} imaginary part
*/
function imag( z ) {
	return z.im;
}

/**
* Returns the larger of two numbers, the second when they are not ordered
* (`@stdlib/math/base/special/fast/max`: a NaN first argument gives the second).
*
* @param {number} x - first number
* @param {number} y - second number
* @returns {number} maximum
*/
function fastMax( x, y ) {
	if ( x > y ) {
		return x;
	}
	return y;
}

/**
* Returns `sqrt( x*x + y*y )` without undue underflow or overflow: Fortran's `ABS` of a COMPLEX value and LAPACK's DLAPY2.
*
* ## Notes
*
* -   When `s = x*x + y*y` is a finite number above `2^-968`, the result is `Math.sqrt( s )`, bit for bit the naive form. Neither square has overflowed, and the larger square is a normal number, so rounding error from a subnormal smaller square is below `2^-107` of the result.
* -   Otherwise a square underflowed or overflowed, and `x` and `y` are first multiplied by `k = 2^600` or `2^-600`, which is exact and brings the larger square into that range; the result is multiplied back by `1/k`. So `hypot( 2^j x, 2^j y ) === 2^j hypot( x, y )` exactly whenever the result is a normal number.
* -   The scale is chosen without a branch around a second square root, so the cost is about that of the naive form (about 6% more in a tight loop). stdlib's `hypot` and `Math.hypot` cost about twelve times as much: their slow paths are branches that keep V8 from compiling the common case tightly.
* -   A NaN argument gives NaN, even when the other argument is infinite (C99's `hypot` gives `Infinity` there), as stdlib's `hypot` does.
*
* @param {number} x - first number (the real part)
* @param {number} y - second number (the imaginary part)
* @returns {number} `sqrt( x*x + y*y )`
*
* @example
* var h = hypot( 3.0e-200, 4.0e-200 );
* // returns 5.0e-200
*/
function hypot( x, y ) {
	const s = ( x * x ) + ( y * y );
	let kinv = 1.0;
	let k = 1.0;
	if ( !( s > HYPOT_SMALL ) ) {
		k = HYPOT_UP;
		kinv = HYPOT_DOWN;
	} else if ( s === Infinity ) {
		k = HYPOT_DOWN;
		kinv = HYPOT_UP;
	}
	const xs = x * k;
	const ys = y * k;
	return Math.sqrt( ( xs * xs ) + ( ys * ys ) ) * kinv;
}

/**
* Tests whether a value is a primitive number (`@stdlib/assert/is-number`, `.isPrimitive`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isNumber( v ) {
	return typeof v === 'number';
}

/**
* Tests whether a value is a primitive integer (`@stdlib/assert/is-integer`, `.isPrimitive`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isInteger( v ) {
	return Number.isInteger( v );
}

/**
* Tests whether a value is a primitive nonnegative integer
* (`@stdlib/assert/is-nonnegative-integer`, `.isPrimitive`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isNonNegativeInteger( v ) {
	return Number.isInteger( v ) && v >= 0;
}

/**
* Tests whether a value is a primitive boolean (`@stdlib/assert/is-boolean`, `.isPrimitive`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isBoolean( v ) {
	return typeof v === 'boolean';
}

/**
* Tests whether a value is a Float64Array (`@stdlib/assert/is-float64array`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isFloat64Array( v ) {
	return v instanceof Float64Array || Object.prototype.toString.call( v ) === '[object Float64Array]';
}

/**
* Tests whether a value is an Int32Array (`@stdlib/assert/is-int32array`).
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isInt32Array( v ) {
	return v instanceof Int32Array || Object.prototype.toString.call( v ) === '[object Int32Array]';
}

/**
* Tests whether a value is a Complex128Array (`@stdlib/assert/is-complex128array`:
* an instance, or an object whose constructor is named so). An instance of
* stdlib's class, or of a subclass, has a constructor named `Complex128Array`
* on its prototype chain; reading the name keeps this module free of imports,
* so a bundle of a routine that imports it does not carry Complex128Array.
*
* @param {*} v - value
* @returns {boolean} boolean
*/
function isComplex128Array( v ) {
	if ( v === null || ( typeof v !== 'object' && typeof v !== 'function' ) ) {
		return false;
	}
	for ( let p = Object.getPrototypeOf( v ); p !== null; p = Object.getPrototypeOf( p ) ) {
		if ( typeof p.constructor === 'function' && p.constructor.name === 'Complex128Array' ) {
			return true;
		}
	}
	return false;
}


// EXPORTS //

export { format, isLayout, isMatrixTriangle, isTransposeOperation, isOperationSide, isDiagonalType, stride2offset, reinterpret, reinterpret64, shape2strides, setNonEnumerableReadOnly, setReadOnly, real, imag, fastMax, hypot, isNumber, isInteger, isNonNegativeInteger, isBoolean, isFloat64Array, isInt32Array, isComplex128Array };
