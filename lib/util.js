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

// Veltkamp's splitting constant, 2^27 + 1 (`fmaSquare`).
const SPLIT = 134217729.0;

// `hypot` computes unscaled when the larger magnitude lies in [2^-450, 2^500] (see its notes).
const HYPOT_SMALL = 2.8510609648967059e-136;
const HYPOT_BIG = 3.273390607896142e+150;

// Exact rescaling factors `hypot` applies outside that range (2^600 and 2^-600).
const HYPOT_UP = 4.149515568880993e+180;
const HYPOT_DOWN = 2.409919865102884e-181;

// ln 2 as a double-double (`log`): LN2_HI = RN( ln 2 ), LN2_LO = RN( ln 2 - LN2_HI ).
const LN2_HI = 0.6931471805599453;
const LN2_LO = 2.3190468138462996e-17;

// `log` scales a subnormal argument by 2^54 first.
const TWO54 = 18014398509481984.0;
const SMALLEST_NORMAL = 2.2250738585072014e-308;

// `log`'s table: log( 1 + j/128 ) for j = -LOG_J0, ..., LOG_J1 as a double-double, built at load by `logTable`.
const LOG_J0 = 38;
const LOG_J1 = 53;
const LOG_HI = new Float64Array( LOG_J0 + LOG_J1 + 1 );
const LOG_LO = new Float64Array( LOG_J0 + LOG_J1 + 1 );

// Scratch view `log` reads and writes an argument's exponent through.
const LOG_F64 = new Float64Array( 1 );
const LOG_U32 = new Uint32Array( LOG_F64.buffer );
const LOG_HIGH_WORD = ( new Uint8Array( new Uint16Array( [ 1 ] ).buffer )[ 0 ] === 1 ) ? 1 : 0;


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
	// A stdlib Complex128Array keeps the whole-array view as `_buffer` (same buffer, byte offset and length as the view built below): return it for offset 0 instead of reading three getters and allocating a view on every call, which cost zhseqr about 10% of its time.
	const buf = x._buffer; // eslint-disable-line no-underscore-dangle
	if ( offset === 0 && buf instanceof Float64Array ) {
		return buf;
	}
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
	// As reinterpret: a stdlib Complex64Array's `_buffer` is the whole-array view.
	const buf = x._buffer; // eslint-disable-line no-underscore-dangle
	if ( offset === 0 && buf instanceof Float32Array ) {
		return buf;
	}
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
* Returns the larger of two numbers, or the other one when one is NaN: IEEE 754 maxNum, which gfortran emits for Fortran `MAX` (`fmaxnm` on arm64; ticket 0058).
*
* @param {number} x - first number
* @param {number} y - second number
* @returns {number} maximum, NaN only when both are NaN
*/
function maxnum( x, y ) {
	if ( Number.isNaN( x ) ) {
		return y;
	}
	if ( Number.isNaN( y ) ) {
		return x;
	}
	return Math.max( x, y );
}

/**
* Returns the smaller of two numbers, or the other one when one is NaN: IEEE 754 minNum, which gfortran emits for Fortran `MIN` (`fminnm` on arm64; ticket 0058).
*
* @param {number} x - first number
* @param {number} y - second number
* @returns {number} minimum, NaN only when both are NaN
*/
function minnum( x, y ) {
	if ( Number.isNaN( x ) ) {
		return y;
	}
	if ( Number.isNaN( y ) ) {
		return x;
	}
	return Math.min( x, y );
}

/**
* Returns `u*u + c` rounded once, as a fused multiply-add `fma( u, u, c )` would: the building block of `hypot` and `cmplx.sqrtTo`, which reproduce the reference's libm.
*
* ## Notes
*
* -   `u*u = uh + ul` exactly (Dekker's product with Veltkamp's split) and `c + uh = th + tl` exactly (Knuth's two-sum), so the exact result is `th + tl + ul`. The sum `v = tl + ul` is rounded, and `th + v` is then the correctly rounded result, except when `v` lands exactly on a midpoint between two doubles next to `th` while `tl + ul` itself does not (its rounding error `ev` is nonzero). That case is detected and the midpoint broken in the direction of `ev`.
* -   Valid for finite `u` and `c >= 0` when `u*u` and `c` are below `2^1000` and the low half of `u*u` is not subnormal, or is too small to move the result: `hypot` and `cmplx.sqrtTo` rescale to keep their operands in that range.
*
* @param {number} u - number squared
* @param {number} c - nonnegative addend
* @returns {number} `u*u + c`, rounded once
*
* @example
* var v = fmaSquare( 3.0, 16.0 );
* // returns 25.0
*/
function fmaSquare( u, c ) {
	const uh = u * u;
	const g = SPLIT * u;
	const hi = g - ( g - u );
	const lo = u - hi;
	const ul = ( ( ( hi * hi ) - uh ) + ( 2.0 * hi * lo ) ) + ( lo * lo );
	const th = c + uh;
	const bv = th - c;
	const tl = ( c - ( th - bv ) ) + ( uh - bv );
	const v = tl + ul;
	const vv = v - tl;
	const ev = ( tl - ( v - vv ) ) + ( ul - vv );
	let s = th + v;
	if ( ev !== 0.0 ) {
		// `th + v` was rounded at a midpoint `m` iff `d = m - s` is half a spacing:
		const d = ( th - s ) + v;
		if ( d !== 0.0 && ( s + ( d + d ) ) - s === d + d && ( d > 0.0 ) === ( ev > 0.0 ) ) {
			s += d + d;
		}
	}
	return s;
}

/**
* Returns `|a|` with the sign of `b`: Fortran's `SIGN( A, B )`, as gfortran evaluates it (C `copysign`).
*
* ## Notes
*
* -   The sign is the sign bit of `b`, so `copysign( a, -0 )` is `-|a|` and `copysign( a, +0 )` is `+|a|`; `copysign( 0, -1 )` is `-0`. Checked against gfortran on every combination of `a` in `{2, -2, 0}` and `b` in `{±0, ±1, ±Inf}` (`lib/util.test.js`, ticket 0153).
* -   A NaN `b` gives `+|a|`, whatever its bits. Fortran leaves `SIGN` of a NaN processor dependent, and gfortran's follows the NaN's sign bit, which the hardware chooses (an arithmetic NaN is negative on x86 and positive on ARM); JavaScript leaves NaN bits to the engine, and V8 changes them between its interpreter and optimized code, so reading them made results depend on how warm the code was (ticket 0160). `+|a|` is what gfortran gives on ARM for a NaN that arithmetic produced.
* -   Every translation of a reference `SIGN` or `DSIGN` uses it. `( Math.sign( b ) || 1 ) * |a|`, `b >= 0 ? |a| : -|a|` and `b < 0 ? -|a| : |a|` all take `-0` as positive, and the `b > 0` forms take `+0` as negative.
*
* @param {number} a - number whose magnitude is returned
* @param {number} b - number whose sign is returned
* @returns {number} `|a|` with the sign of `b`
*
* @example
* var v = copysign( 2.0, -0.0 );
* // returns -2.0
*/
function copysign( a, b ) {
	const m = Math.abs( a );
	if ( b < 0.0 || ( b === 0.0 && 1.0 / b < 0.0 ) ) {
		return -m;
	}
	return m;
}

/**
* Returns `sqrt( x*x + y*y )` without undue underflow or overflow, bit for bit as gfortran's runtime `ABS` of a COMPLEX*16 value computes it (libm `cabs`).
*
* ## Notes
*
* -   With `a = max( |x|, |y| )` and `b = min( |x|, |y| )`, the result is `sqrt( fma( b, b, a*a ) )`: the larger square is rounded, and the smaller square is added to it with one rounding. This is the macOS libm `cabs` and `hypot` the reference fixtures are generated with: over three million random pairs across the whole exponent range, near-ties and the special values it matches gfortran's `ABS` bit for bit (`lib/util.test.js`, ticket 0150). It is not correctly rounded (about 16% of ordinary results differ from the correctly rounded value), nor the naive `sqrt( x*x + y*y )` (about 5%).
* -   The fused multiply-add is emulated (`fmaSquare`).
* -   When `a` lies outside `[2^-450, 2^500]`, `x` and `y` are first multiplied by `k = 2^600` or `2^-600`, which is exact, and the result by `1/k`. So `hypot( 2^j x, 2^j y ) === 2^j hypot( x, y )` exactly whenever the result is a normal number.
* -   An infinite argument gives `Infinity`, even when the other is NaN, as C99 `hypot` and `cabs` do; otherwise a NaN argument gives NaN.
* -   LAPACK's DLAPY2 is a different formula (`w*sqrt( 1 + (z/w)^2 )`): its call sites use the `dlapy2` module.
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
	const ax = Math.abs( x );
	const ay = Math.abs( y );

	// `Math.max` and `Math.min` rather than a swap: the branch would be unpredictable, and costs about as much as the rest.
	let a = Math.max( ax, ay );
	let b = Math.min( ax, ay );
	let kinv = 1.0;
	if ( !( a >= HYPOT_SMALL && a <= HYPOT_BIG ) ) {
		if ( ax === Infinity || ay === Infinity ) {
			return Infinity;
		}
		if ( a !== a ) {
			return NaN;
		}
		if ( a === 0.0 ) {
			return 0.0;
		}
		if ( a > HYPOT_BIG ) {
			a *= HYPOT_DOWN;
			b *= HYPOT_DOWN;
			kinv = HYPOT_UP;
		} else {
			a *= HYPOT_UP;
			b *= HYPOT_UP;
			kinv = HYPOT_DOWN;
		}
	}
	return Math.sqrt( fmaSquare( b, a * a ) ) * kinv;
}

/**
* Returns `a*b - p` exactly, for `p` the rounded product `a*b` (Dekker's product with Veltkamp's split).
*
* @private
* @param {number} a - first factor
* @param {number} b - second factor
* @param {number} p - `a*b`, rounded
* @returns {number} rounding error of the product
*/
function productError( a, b, p ) {
	const ga = SPLIT * a;
	const ah = ga - ( ga - a );
	const al = a - ah;
	const gb = SPLIT * b;
	const bh = gb - ( gb - b );
	const bl = b - bh;
	return ( ( ( ah * bh ) - p ) + ( ah * bl ) + ( al * bh ) ) + ( al * bl );
}

/**
* Fills `log`'s table with `log( 1 + j/128 )` as double-doubles, from the series `log( m ) = 2 atanh( s ) = 2 s sum_k s^(2k)/(2k+1)`, `s = (m-1)/(m+1)`, evaluated in double-double to about 2^-100.
*
* @private
*/
function logTable() {
	let ph;
	let pl;
	let th;
	let tl;
	let ch;
	let cl;
	let d;
	let e;
	let h;
	let j;
	let k;
	let l;
	let m;
	let p;
	let s;
	let v;
	for ( j = -LOG_J0; j <= LOG_J1; j++ ) {
		m = 1.0 + ( j / 128.0 );
		if ( j === 0 ) {
			LOG_HI[ LOG_J0 ] = 0.0;
			LOG_LO[ LOG_J0 ] = 0.0;
			continue;
		}

		// s = f/(2+f) with f = m - 1 (exact); 2+f is exact too
		const f = m - 1.0;
		const sh = f / ( 2.0 + f );
		const sl = ( ( f - ( sh * ( 2.0 + f ) ) ) - productError( sh, 2.0 + f, sh * ( 2.0 + f ) ) ) / ( 2.0 + f );

		// t = s^2
		p = sh * sh;
		e = productError( sh, sh, p ) + ( 2.0 * sh * sl );
		th = p + e;
		tl = e - ( th - p );

		// P = sum_{k=0}^{24} t^k/(2k+1) by Horner's rule
		ph = 1.0 / 49.0;
		pl = 0.0;
		for ( k = 23; k >= 0; k-- ) {
			p = ph * th;
			e = productError( ph, th, p ) + ( ( ph * tl ) + ( pl * th ) );
			h = p + e;
			l = e - ( h - p );
			d = ( 2 * k ) + 1;
			ch = 1.0 / d;
			cl = ( ( 1.0 - ( ch * d ) ) - productError( ch, d, ch * d ) ) / d;
			s = h + ch;
			v = s - h;
			e = ( ( h - ( s - v ) ) + ( ch - v ) ) + l + cl;
			ph = s + e;
			pl = e - ( ph - s );
		}

		// log( m ) = 2 s P
		p = sh * ph;
		e = productError( sh, ph, p ) + ( ( sh * pl ) + ( sl * ph ) );
		h = p + e;
		LOG_HI[ j + LOG_J0 ] = 2.0 * h;
		LOG_LO[ j + LOG_J0 ] = 2.0 * ( e - ( h - p ) );
	}
}

/**
* Returns the natural logarithm of `x`, correctly rounded: Fortran's `LOG` of a double precision value, which gfortran evaluates with libm `log`.
*
* ## Notes
*
* -   V8's `Math.log` is not correctly rounded: it differs from gfortran's `LOG` in the last bit for about 2% of arguments, including `log( 3 )` and 1,934 of the integers up to 200,000 (ticket 0172). macOS libm's `log`, which the reference fixtures are generated with, is not correctly rounded either, but much closer: over two million arguments across the whole range it differs from the correctly rounded value 317 times, each a near tie (the exact value within 0.007 ulp of a midpoint). This function is correctly rounded (checked against 50-digit decimal logarithms on 300,000 arguments, edge cases included), so it agrees with gfortran's `LOG` except at those ties, where it is the more accurate: on every integer up to 9,169 and all but 14 up to 200,000 (`lib/util.test.js`).
* -   `x = 2^k m` with `m` in `[sqrt(1/2), sqrt(2)]`, and `c = 1 + j/128` the nearest table point to `m`. Then `log( x ) = k ln 2 + log( c ) + 2 atanh( s )`, `s = (m-c)/(m+c)` with `|s| < 0.003`, summed in double-double: `k ln 2` and `log( c )` (a table built at load) are double-doubles, `2s` is formed with its rounding error, and the rest of the series, `2s( s^2/3 + s^4/5 + s^6/7 )`, is below `10^-5 |2s|`, so its double rounding error is below `2^-70` of the result. Near 1, `k = j = 0` and the result is `2 atanh( s )` alone, with no cancellation.
* -   `log( ±0 )` is `-Infinity`, `log( Infinity )` is `Infinity`, and a negative or NaN argument gives NaN, as libm.
* -   About four times the cost of `Math.log`.
*
* @param {number} x - argument
* @returns {number} natural logarithm of `x`
*
* @example
* var v = log( 3.0 );
* // returns 1.0986122886681098
*/
function log( x ) {
	let k = 0;
	if ( !( x > 0.0 && x < Infinity ) ) {
		if ( x === 0.0 ) {
			return -Infinity;
		}
		return ( x === Infinity ) ? x : NaN;
	}
	if ( x < SMALLEST_NORMAL ) {
		x *= TWO54;
		k = -54;
	}

	// x = 2^k m, m in [1, 2), then [sqrt(1/2), sqrt(2)]
	LOG_F64[ 0 ] = x;
	const hw = LOG_U32[ LOG_HIGH_WORD ];
	k += ( hw >>> 20 ) - 1023;
	LOG_U32[ LOG_HIGH_WORD ] = ( hw & 0x000fffff ) | 0x3ff00000;
	let m = LOG_F64[ 0 ];
	if ( m > Math.SQRT2 ) {
		m *= 0.5;
		k += 1;
	}
	const j = Math.round( ( m - 1.0 ) * 128.0 );
	const c = 1.0 + ( j / 128.0 );

	// s = (m-c)/(m+c) = sh + sl: m - c is exact (Sterbenz), m + c = dh + dl exactly (TwoSum)
	const f = m - c;
	const dh = m + c;
	const bv = dh - m;
	const dl = ( m - ( dh - bv ) ) + ( c - bv );
	const sh = f / dh;
	const sl = ( ( ( f - ( sh * dh ) ) - productError( sh, dh, sh * dh ) ) - ( sh * dl ) ) / dh;
	const t = sh * sh;
	const tail = ( 2.0 * sh ) * ( t * ( 0.3333333333333333 + ( t * ( 0.2 + ( t * 0.14285714285714285 ) ) ) ) );

	// k ln 2 + log( c ) + 2 s + tail, in double-double
	let hi = k * LN2_HI;
	let lo = productError( k, LN2_HI, hi ) + ( k * LN2_LO );
	let s = hi + LOG_HI[ j + LOG_J0 ];
	let v = s - hi;
	lo += ( ( hi - ( s - v ) ) + ( LOG_HI[ j + LOG_J0 ] - v ) ) + LOG_LO[ j + LOG_J0 ];
	hi = s;
	s = hi + ( 2.0 * sh );
	v = s - hi;
	lo += ( ( hi - ( s - v ) ) + ( ( 2.0 * sh ) - v ) ) + ( ( 2.0 * sl ) + tail );
	return s + lo;
}

/**
* Returns `x` raised to an integer power `m`, as gfortran evaluates `X**M` for a double `X` and an integer `M` known only at run time (libgcc's `__powidf2`).
*
* ## Notes
*
* -   Binary exponentiation: `y` collects the squares `x, x^2, x^4, ...` selected by the bits of `|m|`, from the lowest bit up, and a negative `m` gives `1/y`. So the result can differ from the correctly rounded power, and from `Math.pow`, in the last bit: `10**37`, `10**57`, `10**-23` and others (`lib/util.test.js`). Fortran code that raises a value to an integer variable (`SCLFAC**IR`) needs this to match the reference.
* -   A constant exponent such as `X**2` is not this: gfortran expands it to `X*X`.
*
* @param {number} x - base
* @param {integer} m - exponent (a non-integer, infinite or NaN `m` gives `NaN`)
* @returns {number} `x` to the power `m`
*
* @example
* var v = powi( 10.0, 37 );
* // returns 1.0000000000000001e+37
*/
function powi( x, m ) {
	if ( !Number.isInteger( m ) ) {
		return NaN;
	}
	let n = ( m < 0 ) ? -m : m;
	let y = ( n % 2 === 1 ) ? x : 1.0;
	n = Math.floor( n / 2 );
	while ( n > 0 ) {
		x *= x;
		if ( n % 2 === 1 ) {
			y *= x;
		}
		n = Math.floor( n / 2 );
	}
	return ( m < 0 ) ? 1.0 / y : y;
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


// MAIN //

logTable();


// EXPORTS //

export { format, isLayout, isMatrixTriangle, isTransposeOperation, isOperationSide, isDiagonalType, stride2offset, reinterpret, reinterpret64, shape2strides, setNonEnumerableReadOnly, setReadOnly, real, imag, fastMax, maxnum, minnum, fmaSquare, hypot, log, copysign, powi, isNumber, isInteger, isNonNegativeInteger, isBoolean, isFloat64Array, isInt32Array, isComplex128Array };
