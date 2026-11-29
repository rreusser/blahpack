#!/usr/bin/env node

/**
* Codemod: replace the stdlib modules that are a few lines each with a
* global, a literal or a named export of lib/util.js, so the modules depend
* on stdlib only for what it actually implements (Complex128Array,
* Complex128, the ndarray constructor, cabs, cdiv).
*
* Each replacement behaves as the stdlib module does on every input:
* lib/util.test.js compares each lib/util.js export with the stdlib module.
*
*   global   @stdlib/array/float64, int32, uint8, float32 (stdlib exports the global)
*   literal  @stdlib/constants/float64/smallest-normal, float32/max, as a module
*            constant under the import's name (`const SAFE_MIN = 2.2250738585072014e-308;`)
*   util     format, the blas option asserts, stride2offset, reinterpret-complex128/64,
*            shape2strides, define-(nonenumerable-)read-only-property, real, imag,
*            fast/max, and the assert/is-* checks (their `.isPrimitive` where the
*            module takes `X$cjs.isPrimitive`)
*
* References to a renamed binding are rewritten scope-aware; a util import
* keeps its local name (`import { setNonEnumerableReadOnly as setReadOnly } …`). Rerunning
* is a no-op; --check (CI) fails while a module file imports one of them.
*
* Usage:
*   node bin/codemod-local-util.mjs [--dry] --all
*   node bin/codemod-local-util.mjs [--dry] <routine> [...]
*   node bin/codemod-local-util.mjs [--dry] <file.js> [...]   any module-like file (lint fixtures)
*   node bin/codemod-local-util.mjs --check
*/

import fs from 'node:fs';
import path from 'node:path';
import * as espree from 'espree';
import * as eslintScope from 'eslint-scope';
import * as vk from 'eslint-visitor-keys';
import { pathToFileURL } from 'node:url';

const ROOT = path.resolve( import.meta.dirname, '..' );
const UTIL = path.join( ROOT, 'lib', 'util.js' );
const argv = process.argv.slice( 2 );
const DRY = argv.includes( '--dry' );
const CHECK = argv.includes( '--check' );
const ALL = argv.includes( '--all' ) || CHECK;
const only = new Set( argv.filter( ( a ) => !a.startsWith( '-' ) && !a.endsWith( '.js' ) ) );
const paths = argv.filter( ( a ) => a.endsWith( '.js' ) ).map( ( a ) => path.resolve( a ) );

// stdlib module -> { global | literal | util (export name), primitive: export for `.isPrimitive` }
const MAP = {
	'@stdlib/array/float64': { global: 'Float64Array' },
	'@stdlib/array/int32': { global: 'Int32Array' },
	'@stdlib/array/uint8': { global: 'Uint8Array' },
	'@stdlib/array/float32': { global: 'Float32Array' },
	'@stdlib/constants/float64/smallest-normal': { literal: '2.2250738585072014e-308' },
	'@stdlib/constants/float32/max': { literal: '3.4028234663852886e+38' },
	'@stdlib/string/format': { util: 'format' },
	'@stdlib/blas/base/assert/is-layout': { util: 'isLayout' },
	'@stdlib/blas/base/assert/is-matrix-triangle': { util: 'isMatrixTriangle' },
	'@stdlib/blas/base/assert/is-transpose-operation': { util: 'isTransposeOperation' },
	'@stdlib/blas/base/assert/is-operation-side': { util: 'isOperationSide' },
	'@stdlib/blas/base/assert/is-diagonal-type': { util: 'isDiagonalType' },
	'@stdlib/strided/base/stride2offset': { util: 'stride2offset' },
	'@stdlib/strided/base/reinterpret-complex128': { util: 'reinterpret' },
	'@stdlib/strided/base/reinterpret-complex64': { util: 'reinterpret64' },
	'@stdlib/ndarray/base/shape2strides': { util: 'shape2strides' },
	'@stdlib/utils/define-nonenumerable-read-only-property': { util: 'setNonEnumerableReadOnly' },
	'@stdlib/utils/define-read-only-property': { util: 'setReadOnly' },
	'@stdlib/complex/float64/real': { util: 'real' },
	'@stdlib/complex/float64/imag': { util: 'imag' },
	'@stdlib/math/base/special/fast/max': { util: 'fastMax' },
	'@stdlib/assert/is-number': { primitive: 'isNumber' },
	'@stdlib/assert/is-integer': { primitive: 'isInteger' },
	'@stdlib/assert/is-nonnegative-integer': { primitive: 'isNonNegativeInteger' },
	'@stdlib/assert/is-boolean': { primitive: 'isBoolean' },
	'@stdlib/assert/is-float64array': { util: 'isFloat64Array' },
	'@stdlib/assert/is-int32array': { util: 'isInt32Array' },
	'@stdlib/assert/is-complex128array': { util: 'isComplex128Array' }
};

function moduleOf( spec ) {
	return spec.replace( /\/lib\/index\.js$/, '' );
}

function files() {
	const out = paths.map( ( file ) => ( { file } ) );
	if ( paths.length && !ALL && !only.size ) {
		return out;
	}
	if ( ALL ) {
		out.push( { file: path.join( ROOT, 'lib', 'cmplx.js' ) } );
	}
	for ( const pkg of [ 'blas', 'lapack', 'arpack' ] ) {
		const dir = path.join( ROOT, 'lib', pkg );
		if ( !fs.existsSync( dir ) ) {
			continue;
		}
		for ( const r of fs.readdirSync( dir ).sort() ) {
			if ( !ALL && !only.has( r ) ) {
				continue;
			}
			for ( const sub of [ 'lib', 'test', 'benchmark', 'examples' ] ) {
				const d = path.join( dir, r, sub );
				if ( fs.existsSync( d ) ) {
					for ( const f of fs.readdirSync( d ) ) {
						if ( f.endsWith( '.js' ) ) {
							out.push( { file: path.join( d, f ) } );
						}
					}
				}
			}
		}
	}
	return out;
}

function parents( ast ) {
	const map = new Map();
	( function walk( n, p ) {
		if ( !n || typeof n.type !== 'string' ) {
			return;
		}
		map.set( n, p );
		for ( const k of vk.KEYS[ n.type ] || [] ) {
			const c = n[ k ];
			if ( Array.isArray( c ) ) {
				c.forEach( ( x ) => walk( x, n ) );
			} else {
				walk( c, n );
			}
		}
	})( ast, null );
	return map;
}

function lineSpan( src, a, b ) {
	const s = src.lastIndexOf( '\n', a - 1 ) + 1;
	let e = src.indexOf( '\n', b );
	e = ( e < 0 ) ? src.length : e + 1;
	return [ s, e ];
}

function fail( f, msg ) {
	throw new Error( `${path.relative( ROOT, f.file )}: ${msg}` );
}

// JSDoc example lines importing a typed-array global under its own name
// (`* import Float64Array from '@stdlib/array/float64/lib/index.js';`): the
// example runs as well without them, so they go too.
const EXAMPLE_GLOBAL = /^[ \t]*\*[ \t]*import (Float64Array|Int32Array|Uint8Array|Float32Array) from '@stdlib\/array\/(float64|int32|uint8|float32)(?:\/lib\/index\.js)?';[ \t]*\n/gm;
const GLOBAL_OF = { 'float64': 'Float64Array', 'int32': 'Int32Array', 'uint8': 'Uint8Array', 'float32': 'Float32Array' };

// Returns the rewritten source, or null when nothing applies.
function rewrite( src0, f ) {
	const src = src0.replace( EXAMPLE_GLOBAL, ( line, name, mod ) => ( ( GLOBAL_OF[ mod ] === name ) ? '' : line ) );
	const out = rewriteImports( src, f );
	if ( out === null ) {
		return ( src === src0 ) ? null : src;
	}
	return out;
}

function rewriteImports( src, f ) {
	const ast = espree.parse( src, { ecmaVersion: 2025, sourceType: 'module', range: true } );
	const targets = [];
	for ( const s of ast.body ) {
		if ( s.type !== 'ImportDeclaration' ) {
			continue;
		}
		const m = MAP[ moduleOf( s.source.value ) ];
		if ( !m || s.specifiers.length !== 1 || s.specifiers[ 0 ].type !== 'ImportDefaultSpecifier' ) {
			continue;
		}
		targets.push( { node: s, local: s.specifiers[ 0 ].local.name, m } );
	}
	if ( !targets.length ) {
		return null;
	}
	const sm = eslintScope.analyze( ast, { ecmaVersion: 2022, sourceType: 'module' } );
	const moduleScope = sm.scopes.find( ( s ) => s.type === 'module' );
	const par = parents( ast );
	const edits = [];
	const named = []; // [ export, local ]
	for ( const t of targets ) {
		const v = moduleScope.variables.find( ( x ) => x.name === t.local );
		const [ a, b ] = lineSpan( src, t.node.range[ 0 ], t.node.range[ 1 ] );
		edits.push( [ a, b, '' ] );
		if ( t.m.util ) {
			named.push( [ t.m.util, t.local ] );
			continue;
		}
		if ( t.m.primitive ) {
			// `import X$cjs from '…'; const X = X$cjs.isPrimitive;`
			for ( const ref of v.references ) {
				const mem = par.get( ref.identifier );
				const decl = mem && par.get( mem );
				const stmt = decl && par.get( decl );
				if ( !mem || mem.type !== 'MemberExpression' || mem.computed || mem.property.name !== 'isPrimitive' || !decl || decl.type !== 'VariableDeclarator' || decl.init !== mem || stmt.declarations.length !== 1 ) {
					fail( f, `${t.local} is used other than as \`const X = ${t.local}.isPrimitive;\`` );
				}
				named.push( [ t.m.primitive, decl.id.name ] );
				const [ c, d ] = lineSpan( src, stmt.range[ 0 ], stmt.range[ 1 ] );
				edits.push( [ c, d, '' ] );
			}
			continue;
		}
		if ( t.m.literal ) {
			// A module constant under the import's own name: no code line changes.
			edits.pop();
			edits.push( [ t.node.range[ 0 ], t.node.range[ 1 ], `const ${t.local} = ${t.m.literal};` ] );
			continue;
		}
		const to = t.m.global;
		if ( t.local === to ) {
			continue; // the import shadowed the global with itself
		}
		for ( const s of sm.scopes ) {
			if ( s.variables.some( ( x ) => x.name === to ) ) {
				fail( f, `declares ${to}` );
			}
		}
		for ( const ref of v.references ) {
			const id = ref.identifier;
			const p = par.get( id );
			edits.push( [ id.range[ 0 ], id.range[ 1 ], ( p && p.type === 'Property' && p.shorthand ) ? `${t.local}: ${to}` : to ] );
		}
	}
	if ( named.length ) {
		let spec = path.relative( path.dirname( f.file ), UTIL ).split( path.sep ).join( '/' );
		if ( !spec.startsWith( '.' ) ) {
			spec = './' + spec;
		}
		const list = named.map( ( [ e, l ] ) => ( e === l ? e : `${e} as ${l}` ) ).join( ', ' );
		// In place of the last stdlib import, so the import block keeps its order.
		const last = ast.body.filter( ( s ) => s.type === 'ImportDeclaration' && /^@stdlib\//.test( s.source.value ) ).pop();
		const [ a ] = lineSpan( src, last.range[ 0 ], last.range[ 1 ] );
		const existing = ast.body.find( ( s ) => s.type === 'ImportDeclaration' && s.source.value === spec );
		if ( existing ) {
			fail( f, `already imports ${spec}` );
		}
		edits.push( [ a, a, `import { ${list} } from '${spec}';\n` ] );
	}
	edits.sort( ( x, y ) => ( y[ 0 ] - x[ 0 ] ) || ( y[ 1 ] - x[ 1 ] ) );
	let out = src;
	for ( const [ a, b, t ] of edits ) {
		out = out.slice( 0, a ) + t + out.slice( b );
	}
	return out;
}

export { rewrite };

// Run as a command (not when bin/gen-ndarray.mjs imports rewrite()).
if ( process.argv[ 1 ] && import.meta.url === pathToFileURL( path.resolve( process.argv[ 1 ] ) ).href ) {
	main();
}

function main() {
	const changed = [];
	for ( const f of files() ) {
		const src = fs.readFileSync( f.file, 'utf8' );
		const out = rewrite( src, f );
		if ( out === null ) {
			continue;
		}
		changed.push( path.relative( ROOT, f.file ) );
		if ( !DRY && !CHECK ) {
			fs.writeFileSync( f.file, out );
		}
	}
	if ( CHECK ) {
		if ( changed.length ) {
			console.error( `${changed.length} module file(s) import a stdlib module lib/util.js or a global replaces (fix: node bin/codemod-local-util.mjs --all):\n  ${changed.slice( 0, 20 ).join( '\n  ' )}` );
			process.exit( 1 );
		}
		console.log( 'no module file imports a stdlib module lib/util.js or a global replaces' );
		process.exit( 0 );
	}
	console.log( `${DRY ? 'would change' : 'changed'}: ${changed.length} file(s)` );
}
