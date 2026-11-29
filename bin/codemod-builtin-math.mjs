#!/usr/bin/env node

/**
* Codemod: replace stdlib math modules that are the JavaScript builtin, or
* behave as it does on the arguments they get, with the builtin.
*
* Most of the code already calls `Math.abs`, `Math.max`, … directly; these
* imports are the minority. Each mapping below is exact:
*
*   @stdlib/math/base/special/abs, sqrt, floor   re-export Math.abs/sqrt/floor
*   @stdlib/math/base/special/trunc              Math.trunc (both keep -0 and NaN)
*   @stdlib/math/base/special/max, min           Math.max/min of two numbers (NaN, -0)
*   @stdlib/number/float64/base/to-float32       Math.fround
*   @stdlib/math/base/assert/is-nan              Number.isNaN, for a number
*   @stdlib/constants/float64/eps, max           Number.EPSILON, Number.MAX_VALUE
*
* and one is exact for how it is used here:
*
*   @stdlib/math/base/special/fast/max, fast/min   `x > y ? x : y`, which
*       differs from Math.max/min only when the FIRST argument is NaN or the
*       two are zeros of opposite sign. Every use is integer size arithmetic
*       (`max( 1, N )`, workspace lengths, zla_gbamv's band limits) except
*       in dtgex2's base.js, whose arguments are floating point; that file
*       is in SKIP.
*
* Not replaced: special/cabs (an overflow-safe hypot, not Math.hypot), and
* pow, sin, cos (fdlibm implementations; tests only).
*
* Files in SKIP are left alone (ticket 0136).
*
* Each reference to the imported binding becomes the builtin (scope-aware:
* a local of the same name is left alone); the import goes. Rerunning is a
* no-op. --check (CI) fails while a module file imports one of them.
*
* Usage:
*   node bin/codemod-builtin-math.mjs [--dry] --all
*   node bin/codemod-builtin-math.mjs [--dry] <routine> [...]
*   node bin/codemod-builtin-math.mjs [--dry] <file.js> [...]   any module-like file (lint fixtures)
*   node bin/codemod-builtin-math.mjs --check
*/

import fs from 'node:fs';
import path from 'node:path';
import * as espree from 'espree';
import * as eslintScope from 'eslint-scope';
import * as vk from 'eslint-visitor-keys';

const ROOT = path.resolve( import.meta.dirname, '..' );
const argv = process.argv.slice( 2 );
const DRY = argv.includes( '--dry' );
const CHECK = argv.includes( '--check' );
const ALL = argv.includes( '--all' ) || CHECK;
const only = new Set( argv.filter( ( a ) => !a.startsWith( '-' ) && !a.endsWith( '.js' ) ) );
// Explicit files (lint rule fixtures, written as module code).
const paths = argv.filter( ( a ) => a.endsWith( '.js' ) ).map( ( a ) => path.resolve( a ) );

const MAP = {
	'@stdlib/math/base/special/abs': 'Math.abs',
	'@stdlib/math/base/special/sqrt': 'Math.sqrt',
	'@stdlib/math/base/special/floor': 'Math.floor',
	'@stdlib/math/base/special/trunc': 'Math.trunc',
	'@stdlib/math/base/special/max': 'Math.max',
	'@stdlib/math/base/special/min': 'Math.min',
	'@stdlib/math/base/special/fast/max': 'Math.max',
	'@stdlib/math/base/special/fast/min': 'Math.min',
	'@stdlib/number/float64/base/to-float32': 'Math.fround',
	'@stdlib/math/base/assert/is-nan': 'Number.isNaN',
	'@stdlib/constants/float64/eps': 'Number.EPSILON',
	'@stdlib/constants/float64/max': 'Number.MAX_VALUE'
};

// base.js files the codemod leaves alone: the lines it would edit carry value
// mutants no test kills, which CI's value-mutants gate checks on edited
// lines (ticket 0136). They keep their stdlib imports until those are killed.
const SKIP = new Set( [
	'lib/lapack/dlasd2/lib/base.js',
	'lib/lapack/dlasd7/lib/base.js',
	'lib/lapack/dtgex2/lib/base.js', // also: its fast/max sees floating point (a NaN norm gives SMLNUM, not NaN)
	'lib/blas/drotmg/lib/base.js',
	'lib/lapack/dlarrr/lib/base.js',
	'lib/lapack/dorbdb5/lib/base.js',
	'lib/lapack/dorbdb6/lib/base.js',
	'lib/lapack/zunbdb5/lib/base.js',
	'lib/lapack/zunbdb6/lib/base.js'
] );

function moduleOf( spec ) {
	return spec.replace( /\/lib\/index\.js$/, '' );
}

function files() {
	const out = paths.map( ( file ) => ( { routine: null, file, base: path.basename( file ) === 'base.js' } ) );
	if ( paths.length && !ALL && !only.size ) {
		return out;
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
							out.push( { routine: r, file: path.join( d, f ), base: sub === 'lib' && f === 'base.js' } );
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

// Returns the rewritten source, or null when nothing applies.
function rewrite( src, f ) {
	if ( SKIP.has( path.relative( ROOT, f.file ).split( path.sep ).join( '/' ) ) ) {
		return null;
	}
	const ast = espree.parse( src, { ecmaVersion: 2025, sourceType: 'module', range: true } );
	const targets = [];
	for ( const s of ast.body ) {
		if ( s.type !== 'ImportDeclaration' ) {
			continue;
		}
		const mod = moduleOf( s.source.value );
		if ( !MAP[ mod ] || s.specifiers.length !== 1 || s.specifiers[ 0 ].type !== 'ImportDefaultSpecifier' ) {
			continue;
		}
		targets.push( { node: s, local: s.specifiers[ 0 ].local.name, to: MAP[ mod ] } );
	}
	if ( !targets.length ) {
		return null;
	}
	const sm = eslintScope.analyze( ast, { ecmaVersion: 2022, sourceType: 'module' } );
	const moduleScope = sm.scopes.find( ( s ) => s.type === 'module' );
	// Math and Number are globals; a local of either name would capture them.
	for ( const s of sm.scopes ) {
		for ( const v of s.variables ) {
			if ( v.name === 'Math' || v.name === 'Number' ) {
				throw new Error( `${path.relative( ROOT, f.file )}: declares ${v.name}` );
			}
		}
	}
	const par = parents( ast );
	const edits = [];
	for ( const t of targets ) {
		const v = moduleScope.variables.find( ( x ) => x.name === t.local );
		for ( const ref of v.references ) {
			const id = ref.identifier;
			const p = par.get( id );
			if ( p && p.type === 'Property' && p.shorthand ) {
				edits.push( [ id.range[ 0 ], id.range[ 1 ], `${t.local}: ${t.to}` ] );
			} else {
				edits.push( [ id.range[ 0 ], id.range[ 1 ], t.to ] );
			}
		}
		const [ a, b ] = lineSpan( src, t.node.range[ 0 ], t.node.range[ 1 ] );
		edits.push( [ a, b, '' ] );
	}
	edits.sort( ( x, y ) => y[ 0 ] - x[ 0 ] );
	let out = src;
	for ( const [ a, b, t ] of edits ) {
		out = out.slice( 0, a ) + t + out.slice( b );
	}
	return out;
}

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
		console.error( `${changed.length} module file(s) import a stdlib module that is a JS builtin (fix: node bin/codemod-builtin-math.mjs --all):\n  ${changed.slice( 0, 20 ).join( '\n  ' )}` );
		process.exit( 1 );
	}
	console.log( `no module file imports a stdlib module that is a JS builtin (except the ${SKIP.size} base.js files in SKIP, ticket 0136)` );
	process.exit( 0 );
}
console.log( `${DRY ? 'would change' : 'changed'}: ${changed.length} file(s)` );
