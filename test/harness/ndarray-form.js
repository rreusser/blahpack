/**
* Checks a module's generated ndarray-object form (`lib/ndarray.js`, ticket
* 0111) against its layout wrapper (`<routine>.js`). Every module's
* generated `test/test.ndarray.js` calls `checkNdarrayForm`.
*
* For a series of random cases (dimensions, option strings and scalars drawn
* from the spec), the wrapper is called on column-major contiguous arrays
* with `WORK = null`, and the ndarray form on stdlib ndarrays holding the
* same logical elements in another layout:
*
*   - `offset`: column-major with padded strides and non-zero offsets. Pure
*     addressing, so every array, scalar output and the return value must
*     agree bit for bit (`Object.is`);
*   - `row-major`: row-major matrices, vector stride 2. The layout-adaptive
*     BLAS kernels may reorder a summation, so values agree to a relative
*     tolerance (test/harness/LEARNINGS.md 2026-07-18), INFO exactly.
*
* Outputs are allocated by the form in some cases and supplied through `out`
* (as views) in others. When the wrapper throws, the form must throw the same
* error class (a message names an argument by position, which differs). Then
* the form's own argument checks: a non-ndarray, a wrong dtype, a
* wrong rank, and each extent one short, must throw TypeError / RangeError
* (or be accepted, where that extent constrains nothing).
*
* The reference and the form share only `strided.js` and `workspace.js`; the
* wrapper reaches them through its own argument handling, so a form that
* passes a wrong stride, offset, dimension or workspace disagrees.
*/

import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import ndarray from '@stdlib/ndarray/base/ctor/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex64Array from '@stdlib/array/complex64/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import RNG from './rng.js';

const require = createRequire( import.meta.url );
const specLib = require( '../../lint/lib/spec.cjs' );

const TOL = 1e-10;
const DTYPE = {
	'float64': [ 'float64', Float64Array, 1 ],
	'float32': [ 'float32', Float32Array, 1 ],
	'complex128': [ 'complex128', Complex128Array, 2 ],
	'complex64': [ 'complex64', Complex64Array, 2 ],
	'int32': [ 'int32', Int32Array, 1 ],
	'bool': [ 'uint8', Uint8Array, 1 ]
};

function isArray( p ) {
	return [ 'matrix', 'vector', 'index' ].includes( p.role );
}

function isOffsetScalar( p ) {
	return p.role === 'scalar' && ( p.element === true || ( p.intent !== 'in' && /^complex/.test( p.dtype ) ) );
}

// `max( 1, X )` is Fortran's minimum storage for an extent X (see
// bin/gen-ndarray.mjs): the logical length is X.
function logical( src ) {
	const m = /^\s*max\(\s*1\s*,\s*([\s\S]*)\)\s*$/.exec( src );
	return m ? m[ 1 ].trim() : src;
}

function evaluate( src, env ) {
	const names = Object.keys( env );
	// eslint-disable-next-line no-new-func
	const f = new Function( 'min', 'max', 'abs', ...names, `return ( ${src} );` );
	return Math.max( 0, f( Math.min, Math.max, Math.abs, ...names.map( ( n ) => env[ n ] ) ) );
}

// The shape the ndarray form gives an array: an output matrix's rows follow
// its flags (lint/lib/spec.cjs `ndShape`, as bin/gen-ndarray.mjs sizes it).
function shapeOf( spec, p, env ) {
	return specLib.ndShape( spec, p ).map( ( e ) => evaluate( logical( e ), env ) );
}

// The parameter names of a function, from its source.
function paramNames( fn ) {
	const m = /^[^(]*\(([^)]*)\)/.exec( fn.toString() );
	return m[ 1 ].split( ',' ).map( ( s ) => s.trim() ).filter( Boolean );
}

// Logical elements of a column-major array of `shape`, as [re, im] or [v].
function fill( p, shape, rng ) {
	const [ , Ctor, w ] = DTYPE[ p.dtype ];
	const n = shape.reduce( ( a, b ) => a * b, 1 );
	const vals = new Float64Array( n * w );
	// Integer inputs are pivots or permutations (0-based, S12): a random
	// permutation of 0..n-1 is valid as either (dlapmt follows K's cycles).
	const perm = [];
	for ( let i = 0; i < n; i++ ) {
		perm.splice( rng.int( 0, i ), 0, i );
	}
	for ( let i = 0; i < n; i++ ) {
		if ( p.dtype === 'int32' ) {
			vals[ i ] = perm[ i ];
		} else if ( p.dtype === 'bool' ) {
			vals[ i ] = rng.int( 0, 1 );
		} else {
			for ( let c = 0; c < w; c++ ) {
				vals[ ( i * w ) + c ] = rng.between( -1, 1 );
			}
		}
	}
	// Square matrices: diagonally dominant, so factorizations proceed.
	if ( shape.length === 2 && shape[ 0 ] === shape[ 1 ] && w && p.dtype !== 'int32' && p.dtype !== 'bool' ) {
		for ( let i = 0; i < shape[ 0 ]; i++ ) {
			vals[ ( i + ( i * shape[ 0 ] ) ) * w ] += shape[ 0 ] + 1;
		}
	}
	return { Ctor, w, vals, n };
}

function typed( Ctor, w, len ) {
	return ( w === 2 ) ? new Ctor( len ) : new Ctor( len );
}

function flat( arr ) {
	if ( arr instanceof Complex128Array ) {
		return new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	}
	if ( arr instanceof Complex64Array ) {
		return new Float32Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	}
	return arr;
}

// Column-major storage holding `vals`, leading dimension `ld`, with four
// columns and 32 slots of slack; every slot outside the logical elements
// is `poison`.
function canonical( f, shape, ld, poison, vs ) {
	const cols = ( shape.length === 2 ) ? shape[ 1 ] : 1;
	const rows = shape[ 0 ];
	const step = ( shape.length === 2 ) ? 1 : vs;
	const data = typed( f.Ctor, f.w, ( ld * ( cols + 4 ) * step ) + 32 );
	const fl = flat( data );
	if ( f.Ctor !== Int32Array && f.Ctor !== Uint8Array ) {
		fl.fill( poison );
	}
	for ( let j = 0; j < cols; j++ ) {
		for ( let i = 0; i < rows; i++ ) {
			for ( let c = 0; c < f.w; c++ ) {
				fl[ ( ( ( i * step ) + ( j * ld ) ) * f.w ) + c ] = f.vals[ ( ( i + ( j * rows ) ) * f.w ) + c ];
			}
		}
	}
	return data;
}

// An ndarray view (stdlib's base ctor) holding `vals` in `layout`.
function view( p, shape, f, layout, rng ) {
	const [ dtype ] = DTYPE[ p.dtype ];
	let strides;
	let len;
	const offset = rng.int( 0, 3 );
	if ( shape.length === 2 ) {
		// Never tight in the bit-exact layout: the reference's leading
		// dimension is padded, and a kernel may take another path for
		// contiguous storage (zunbdb6, 1 ULP); row-major views may be tight.
		const pad = rng.int( ( layout === 'row-major' ) ? 0 : 1, 2 );
		if ( layout === 'row-major' ) {
			strides = [ shape[ 1 ] + pad, 1 ];
		} else {
			strides = [ 1, shape[ 0 ] + pad ];
		}
		// As much slack as the reference's storage (canonical()): a routine
		// writing past its array (out of contract) must not differ by that.
		len = offset + ( ( Math.max( shape[ 0 ], shape[ 1 ] ) + pad + 4 ) * ( Math.max( shape[ 0 ], shape[ 1 ] ) + pad + 4 ) ) + 32;
	} else {
		const s = ( layout === 'row-major' ) ? 2 : 1;
		strides = [ s ];
		len = offset + ( s * ( shape[ 0 ] + 4 ) * 4 ) + 32;
	}
	const data = typed( f.Ctor, f.w, len );
	const fl = flat( data );
	// Poisoned as the reference's first run is (NaN): a read outside the
	// logical elements sees the same value in both.
	if ( f.Ctor !== Int32Array && f.Ctor !== Uint8Array ) {
		fl.fill( NaN );
	}
	forEach( shape, ( i, j, k ) => {
		const at = offset + ( i * strides[ 0 ] ) + ( ( shape.length === 2 ) ? j * strides[ 1 ] : 0 );
		for ( let c = 0; c < f.w; c++ ) {
			fl[ ( at * f.w ) + c ] = f.vals[ ( k * f.w ) + c ];
		}
	} );
	return new ndarray( dtype, data, shape, strides, offset, ( layout === 'row-major' ) ? 'row-major' : 'column-major' );
}

// Calls fn( i, j, k ) for each logical element, k its column-major index.
function forEach( shape, fn ) {
	if ( shape.length === 1 ) {
		for ( let i = 0; i < shape[ 0 ]; i++ ) {
			fn( i, 0, i );
		}
		return;
	}
	for ( let j = 0; j < shape[ 1 ]; j++ ) {
		for ( let i = 0; i < shape[ 0 ]; i++ ) {
			fn( i, j, i + ( j * shape[ 0 ] ) );
		}
	}
}

// Logical elements of an ndarray, column-major, flattened per component.
function elementsOf( x, w ) {
	const out = [];
	const fl = flat( x.data );
	forEach( x.shape, ( i, j ) => {
		const at = x.offset + ( i * x.strides[ 0 ] ) + ( ( x.shape.length === 2 ) ? j * x.strides[ 1 ] : 0 );
		for ( let c = 0; c < w; c++ ) {
			out.push( fl[ ( at * w ) + c ] );
		}
	} );
	return out;
}

function elementsOfCanonical( data, shape, w, ld, vs ) {
	const out = [];
	const fl = flat( data );
	const step = ( shape.length === 2 ) ? 1 : vs;
	forEach( shape, ( i, j ) => {
		for ( let c = 0; c < w; c++ ) {
			out.push( fl[ ( ( ( i * step ) + ( j * ld ) ) * w ) + c ] );
		}
	} );
	return out;
}

function agree( got, want, exact, what ) {
	assert.equal( got.length, want.length, `${what}: length` );
	let scale = 0;
	for ( const v of want ) {
		if ( Number.isFinite( v ) ) {
			scale = Math.max( scale, Math.abs( v ) );
		}
	}
	// Inputs are O(1): a value much smaller (an error bound of rounding
	// size, dsysvx's FERR) is noise that a reordered sum changes entirely.
	const tol = TOL * Math.max( scale, 1 );
	for ( let i = 0; i < got.length; i++ ) {
		if ( Object.is( got[ i ], want[ i ] ) ) {
			continue;
		}
		if ( exact || !( Math.abs( got[ i ] - want[ i ] ) <= tol ) ) {
			assert.fail( `${what}[${i}]: ndarray form ${got[ i ]}, wrapper ${want[ i ]}${exact ? ' (offset layout: must be bit-identical)' : ''}` );
		}
	}
}

function scalarValue( p, rng, env ) {
	if ( p.dtype === 'string' ) {
		return 'N';
	}
	if ( /^complex/.test( p.dtype ) ) {
		return new Complex128( rng.between( -1, 1 ), rng.between( -1, 1 ) );
	}
	if ( p.dtype === 'int32' ) {
		const hi = Math.max( 1, ...Object.values( env ).filter( ( v ) => typeof v === 'number' ) );
		return rng.int( 1, hi );
	}
	if ( p.dtype === 'bool' ) {
		return rng.int( 0, 1 ) === 1;
	}
	return rng.between( 0, 1 );
}

function finite( v ) {
	if ( Array.isArray( v ) ) {
		return v.every( finite );
	}
	return typeof v !== 'number' || Number.isFinite( v );
}

function sameDeep( a, b ) {
	if ( Array.isArray( a ) && Array.isArray( b ) ) {
		return a.length === b.length && a.every( ( x, i ) => sameDeep( x, b[ i ] ) );
	}
	if ( a && b && typeof a === 'object' ) {
		return String( a ) === String( b );
	}
	return Object.is( a, b );
}

/**
* Registers the ndarray-form tests of one module.
*
* @param {Function} test - node:test's `test`
* @param {Object} o - module
* @param {Object} o.spec - spec/<routine>.json
* @param {Function} o.form - the ndarray-object form (lib/ndarray.js)
* @param {Function} o.wrapper - the layout wrapper (lib/<routine>.js)
* @param {integer} [o.cases=24] - number of random cases
*/
function checkNdarrayForm( test, o ) {
	const spec = o.spec;
	const groups = specLib.baseGroups( spec );
	const params = groups.map( ( g ) => g.param );
	const positional = paramNames( o.form );
	const byName = new Map( params.map( ( p ) => [ p.name, p ] ) );
	const dims = params.filter( ( p ) => p.role === 'dim' );
	const flags = params.filter( ( p ) => p.role === 'flag' );
	const inArrays = params.filter( ( p ) => isArray( p ) && p.intent !== 'out' );
	const outArrays = params.filter( ( p ) => isArray( p ) && p.intent === 'out' );
	const scalarOut = params.filter( ( p ) => p.role === 'scalar' && p.intent !== 'in' );
	const ret = spec.returns || { 'kind': 'none' };
	const cases = o.cases || 24;
	const optionValues = Object.fromEntries( flags.map( ( p ) => [ p.name, specLib.optionValues( spec, p.fortran ) || [ 'N' ] ] ) );

	// One case: its values, the wrapper's run, and the form's arguments.
	function build( seed, layout, supplyOut, poison ) {
		const rng = new RNG( seed );
		const env = {};
		// A dimension no shape binds stays an argument; it is often a block
		// size (dsytri_3x's nb), and 0 would never advance, so draw it >= 1.
		dims.forEach( ( p ) => {
			env[ p.name ] = rng.int( positional.includes( p.name ) ? 1 : 0, 4 );
		} );
		flags.forEach( ( p ) => {
			env[ p.name ] = rng.pick( optionValues[ p.name ] );
		} );
		params.filter( ( p ) => p.role === 'scalar' && p.intent !== 'out' ).forEach( ( p ) => {
			env[ p.name ] = scalarValue( p, rng, env );
		} );
		const arrays = {};
		for ( const p of [ ...inArrays, ...outArrays ] ) {
			const shape = shapeOf( spec, p, env );
			// An index output starts as its "none" (-1, CONVENTIONS S12), as the ndarray form allocates it.
			const f = ( p.intent === 'out' ) ? Object.assign( fill( p, shape, rng ), { 'vals': new Float64Array( shape.reduce( ( a, b ) => a * b, 1 ) * DTYPE[ p.dtype ][ 2 ] ).fill( ( p.none === void 0 ) ? 0 : p.none ) } ) : fill( p, shape, rng );
			// A generous leading dimension: any the wrapper's LD rule allows.
			const ld = ( shape.length === 2 ) ? Math.max( 1, shape[ 0 ], ...dims.map( ( d ) => env[ d.name ] ) ) + 2 : shape[ 0 ];
			// Vectors get the view's stride in the reference too: some
			// routines branch on a unit stride, as the reference does
			// (dla_gbamv's INCX = 1 path indexes x differently; its LEARNINGS).
			const vs = ( layout === 'row-major' ) ? 2 : 1;
			arrays[ p.name ] = { p, shape, f, ld, vs, ref: canonical( f, shape, ld, ( poison === void 0 ) ? NaN : poison, vs ), nd: view( p, shape, f, layout, rng ) };
		}
		// The wrapper's arguments (lint/lib/spec.cjs `wrapper`).
		const wargs = specLib.takesOrder( spec ) ? [ 'column-major' ] : [];
		const scalarArrays = {};
		for ( const g of groups ) {
			const p = g.param;
			if ( !g.names.length ) {
				continue;
			}
			if ( p.role === 'workspace' ) {
				wargs.push( null );
			} else if ( isArray( p ) ) {
				const a = arrays[ p.name ];
				wargs.push( a.ref, ( g.names.length === 4 ) ? a.ld : a.vs );
			} else if ( p.role === 'scalar' && ( p.intent !== 'in' || isOffsetScalar( p ) ) ) {
				const [ , Ctor ] = DTYPE[ p.dtype ] || DTYPE.float64;
				const arr = new Ctor( 1 );
				if ( p.intent !== 'out' ) {
					if ( /^complex/.test( p.dtype ) ) {
						arr.set( env[ p.name ], 0 );
					} else {
						arr[ 0 ] = env[ p.name ];
					}
				}
				scalarArrays[ p.name ] = arr;
				wargs.push( arr );
			} else {
				wargs.push( env[ p.name ] );
			}
		}
		// The form's arguments: by its parameter names.
		const out = {};
		if ( supplyOut ) {
			outArrays.forEach( ( p ) => {
				out[ p.name ] = arrays[ p.name ].nd;
			} );
		}
		const fargs = positional.map( ( n ) => {
			if ( n === 'out' ) {
				return supplyOut ? out : void 0;
			}
			const p = byName.get( n );
			assert.ok( p, `ndarray form parameter ${n} is not a spec parameter` );
			return isArray( p ) ? arrays[ n ].nd : env[ n ];
		} );
		return { env, arrays, wargs, fargs, scalarArrays };
	}

	// A wrapper run's results: its return value (a returned array is one of
	// the arrays, with its padding, so it is left out), scalar outputs and
	// every array's logical elements.
	function snapshot( r, kk ) {
		return [ ( typeof r.value === 'object' ) ? null : r.value, ...Object.values( kk.scalarArrays ).map( ( x ) => Array.from( flat( x ) ) ), ...Object.values( kk.arrays ).map( ( x ) => elementsOfCanonical( x.ref, x.shape, x.f.w, x.ld, x.vs ) ) ];
	}

	// Do two wrapper runs (same values, different poison) agree?
	function sameRun( a, b, ka, kb ) {
		if ( a.error || b.error ) {
			return Boolean( a.error && b.error && a.error.constructor === b.error.constructor );
		}
		return sameDeep( snapshot( a, ka ), snapshot( b, kb ) );
	}

	function run( fn, args ) {
		try {
			return { 'value': fn( ...args ) };
		} catch ( e ) {
			return { 'error': e };
		}
	}

	test( `${spec.routine} ndarray form agrees with the layout wrapper`, () => {
		let compared = 0;
		for ( let c = 0; c < cases; c++ ) {
			const layout = ( c % 3 === 2 ) ? 'row-major' : 'offset';
			const exact = layout === 'offset';
			const k = build( 1000 + c, layout, c % 2 === 1 );
			const want = run( o.wrapper, k.wargs );
			// The same call with other poison outside the logical elements: a
			// different result means the routine read outside its arrays (an
			// index scalar out of range), so the case says nothing.
			const k2 = build( 1000 + c, layout, c % 2 === 1, -3.25 );
			if ( !sameRun( want, run( o.wrapper, k2.wargs ), k, k2 ) ) {
				continue;
			}
			// The reference failed on a value read from outside its storage
			// (a negative index): the call is out of contract.
			if ( want.error && /Value: `(?:undefined|NaN)`/.test( want.error.message ) && !/^invalid argument\. (?:First|Second|Third|Fourth|Fifth|Sixth|Seventh|Eighth|Ninth|Tenth|\w+th) argument/.test( want.error.message ) ) {
				continue;
			}
			// From finite inputs a call within the routine's contract gives
			// finite results; a NaN or infinity means it is not (more
			// selected vectors than columns, M > N where M <= N is assumed).
			if ( !want.error && !finite( snapshot( want, k ) ) ) {
				continue;
			}
			const got = run( o.form, k.fargs );
			const where = `case ${c} (${layout}, ${JSON.stringify( k.env, ( key, v ) => ( v instanceof Complex128 ) ? String( v ) : v )})`;
			if ( want.error ) {
				assert.ok( got.error, `${where}: the wrapper threw "${want.error.message}", the ndarray form did not` );
				// The class only: a message names an argument by its position,
				// which differs between the forms.
				assert.equal( got.error.constructor, want.error.constructor, `${where}: error class (wrapper: ${want.error.message}; form: ${got.error.message})` );
				continue;
			}
			if ( got.error ) {
				assert.fail( `${where}: the ndarray form threw "${got.error.message}", the wrapper did not` );
			}
			compared += 1;
			const res = got.value;
			for ( const name of Object.keys( k.arrays ) ) {
				const a = k.arrays[ name ];
				let nd = a.nd;
				if ( a.p.intent === 'out' ) {
					// An array-returning routine returns its output itself (dcopy's y).
					nd = ( ret.kind === 'array' && ret.param === name ) ? res : res[ name ];
				}
				assert.deepEqual( Array.from( nd.shape ), a.shape, `${where}: ${name} shape` );
				agree( elementsOf( nd, a.f.w ), elementsOfCanonical( a.ref, a.shape, a.f.w, a.ld, a.vs ), exact, `${where}: ${name}` );
				if ( a.p.intent === 'out' && c % 2 === 1 ) {
					assert.equal( nd, a.nd, `${where}: out.${name} is the array supplied` );
				}
			}
			if ( ret.kind === 'info' ) {
				assert.equal( res.info, want.value, `${where}: info` );
			} else if ( ret.kind === 'value' ) {
				if ( typeof want.value === 'number' ) {
					agree( [ res ], [ want.value ], exact, `${where}: return value` );
				} else {
					assert.equal( String( res ), String( want.value ), `${where}: return value` );
				}
			} else if ( ret.kind === 'array' && ( k.arrays[ ret.param ].p.intent !== 'out' || c % 2 === 1 ) ) {
				assert.equal( res, k.arrays[ ret.param ].nd, `${where}: returns ${ret.param}` );
			}
			for ( const p of scalarOut ) {
				const w = k.scalarArrays[ p.name ];
				let expect;
				if ( /^complex/.test( p.dtype ) ) {
					expect = String( w.get( 0 ) );
					assert.equal( String( res[ p.name ] ), expect, `${where}: ${p.name}` );
				} else {
					expect = ( p.dtype === 'bool' ) ? ( w[ 0 ] !== 0 ) : w[ 0 ];
					if ( typeof expect === 'number' ) {
						agree( [ res[ p.name ] ], [ expect ], exact, `${where}: ${p.name}` );
					} else {
						assert.equal( res[ p.name ], expect, `${where}: ${p.name}` );
					}
				}
			}
		}
		assert.ok( compared > 0, `no case ran to completion in both forms (${cases} cases)` );
	} );

	test( `${spec.routine} ndarray form rejects arrays of the wrong kind or shape`, () => {
		// A case whose arrays are all non-empty, so every extent can shrink.
		let k = null;
		for ( let s = 0; s < 200 && !k; s++ ) {
			const cand = build( 5000 + s, 'offset', true );
			if ( Object.values( cand.arrays ).every( ( a ) => a.shape.every( ( n ) => n > 0 ) ) && !run( o.wrapper, build( 5000 + s, 'offset', true ).wargs ).error ) {
				k = Object.assign( cand, { 'seed': 5000 + s } );
			}
		}
		assert.ok( k, 'no case with every extent above 0 that the wrapper accepts' );
		const names = Object.keys( k.arrays );
		const reject = ( args, Err, what ) => {
			const r = run( o.form, args );
			assert.ok( r.error instanceof Err, `${what}: expected ${Err.name}, got ${r.error ? r.error.constructor.name + ' ' + r.error.message : 'no error'}` );
		};
		for ( const name of names ) {
			const a = k.arrays[ name ];
			const slot = positional.indexOf( name );
			const put = ( v ) => {
				const args = build( k.seed, 'offset', true ).fargs;
				if ( slot >= 0 ) {
					args[ slot ] = v;
				} else {
					args[ positional.indexOf( 'out' ) ] = Object.assign( {}, args[ positional.indexOf( 'out' ) ], { [ name ]: v } );
				}
				return args;
			};
			const fresh = () => build( k.seed, 'offset', true ).arrays[ name ].nd;
			reject( put( {} ), TypeError, `${name} = {}` );
			const wrong = ( a.p.dtype === 'int32' ) ? 'float64' : 'int32';
			const x = fresh();
			reject( put( new ndarray( wrong, ( wrong === 'int32' ) ? new Int32Array( x.data.length ) : new Float64Array( x.data.length ), x.shape, x.strides, x.offset, x.order ) ), TypeError, `${name} with dtype ${wrong}` );
			reject( put( new ndarray( x.dtype, x.data, [ ...x.shape, 1 ], [ ...x.strides, 1 ], x.offset, x.order ) ), TypeError, `${name} with an extra dimension` );
			// Each extent one short: rejected, unless it constrains nothing.
			x.shape.forEach( ( n, ax ) => {
				const y = fresh();
				const shape = y.shape.slice();
				shape[ ax ] = n - 1;
				const r = run( o.form, put( new ndarray( y.dtype, y.data, shape, y.strides, y.offset, y.order ) ) );
				if ( r.error ) {
					assert.ok( r.error instanceof RangeError || r.error instanceof TypeError, `${name}.shape[${ax}] one short: ${r.error.constructor.name} ${r.error.message}` );
				}
			} );
		}
	} );
}

export default checkNdarrayForm;
