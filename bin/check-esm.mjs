#!/usr/bin/env node

/**
* Checks the npm build in `dist/esm/` (bin/build-esm.mjs; ticket 0112):
*
*   1. structure   every package.json export's `default` file exists, with a
*                  source map that embeds its sources;
*   2. imports     every file imports only relative paths (no package: the
*                  install has no stdlib but @stdlib/types) and calls no
*                  `require(`;
*   3. Node        every entry loads: a routine's default export is a function
*                  with `.strided`, an ndarray form's is a function, the barrel
*                  has every routine and is the same object as each subpath;
*   4. results     the CASES (bin/lib/dist-cases.mjs) give the same results, bit
*                  for bit, from dist/esm/ and from the source in lib/.
*
* Usage:
*   node bin/check-esm.mjs [--dir <dir>]     (default: dist/esm; build it first)
*/

import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { CASES } from './lib/dist-cases.mjs';

const ROOT = path.resolve( import.meta.dirname, '..' );
const args = process.argv.slice( 2 );
const DIR = path.resolve( ROOT, ( args.indexOf( '--dir' ) >= 0 ) ? args[ args.indexOf( '--dir' ) + 1 ] : path.join( 'dist', 'esm' ) );
const errors = [];
const fail = ( m ) => errors.push( m );

if ( !fs.existsSync( DIR ) ) {
	console.error( `${path.relative( ROOT, DIR )}/ does not exist: run npm run build:esm first` );
	process.exit( 1 );
}
const pkg = JSON.parse( fs.readFileSync( path.join( ROOT, 'package.json' ), 'utf8' ) );
const subs = Object.keys( pkg.exports ).filter( ( k ) => !k.includes( '*' ) );

// 1. Structure: the exports' files, from dist/esm/.
const fileOf = ( sub ) => path.join( ROOT, pkg.exports[ sub ].default );
for ( const sub of subs ) {
	const d = pkg.exports[ sub ].default || '';
	if ( !d.startsWith( './dist/esm/' ) ) {
		fail( `${sub}: default is ${d}, not dist/esm/` );
		continue;
	}
	const f = fileOf( sub );
	if ( !fs.existsSync( f ) ) {
		fail( `${sub}: ${path.relative( ROOT, f )} missing` );
		continue;
	}
	const map = f + '.map';
	if ( !fs.existsSync( map ) ) {
		fail( `${sub}: no source map` );
		continue;
	}
	const m = JSON.parse( fs.readFileSync( map, 'utf8' ) );
	if ( !m.sourcesContent || m.sourcesContent.length !== m.sources.length || m.sourcesContent.some( ( c ) => !c ) ) {
		fail( `${sub}: source map does not embed every source` );
	}
}

// 2. Imports, read from the minified output by pattern. `(?<!["'.\w$])`
// skips a property named `from`/`import` (`"from",function…`).
const IMPORT = /(?<!["'.\w$])(?:from|import)\s*["']([^"']+)["']|(?<!["'.\w$])import\s*\(/g;
let files = 0;
for ( const rel of fs.readdirSync( DIR, { recursive: true } ) ) {
	if ( !rel.endsWith( '.js' ) ) {
		continue;
	}
	files += 1;
	const src = fs.readFileSync( path.join( DIR, rel ), 'utf8' );
	for ( const m of src.matchAll( IMPORT ) ) {
		if ( m[ 1 ] === void 0 ) {
			fail( `${rel}: dynamic import()` );
		} else if ( !/^\.\.?\//.test( m[ 1 ] ) ) {
			fail( `${rel}: imports ${m[ 1 ]}` );
		}
	}
	if ( /(?<!["'.\w$])require\s*\(/.test( src ) ) {
		fail( `${rel}: calls require()` );
	}
}

// 3. Node.
const barrel = await import( pathToFileURL( fileOf( '.' ) ) );
let loaded = 0;
for ( const sub of subs.filter( ( s ) => s !== '.' ) ) {
	let m;
	try {
		m = ( await import( pathToFileURL( fileOf( sub ) ) ) ).default;
	} catch ( e ) {
		fail( `${sub}: ${e.message}` );
		continue;
	}
	loaded += 1;
	if ( typeof m !== 'function' ) {
		fail( `${sub}: default export is not a function` );
	} else if ( !sub.endsWith( '/ndarray' ) ) {
		if ( typeof m.strided !== 'function' ) {
			fail( `${sub}: no .strided` );
		}
		const name = sub.split( '/' ).pop().replace( /_(\w)/g, ( x, c ) => c );
		const inBarrel = Object.entries( barrel ).find( ( [ k ] ) => k.toLowerCase() === sub.split( '/' ).pop().toLowerCase() || k === name );
		if ( !inBarrel || inBarrel[ 1 ] !== m ) {
			fail( `${sub}: the barrel's export is not the subpath's default` );
		}
	}
}

// 4. Results against the source.
const sourceOf = ( r ) => {
	const [ pk, name, nd ] = r.split( '/' );
	return path.join( ROOT, 'lib', pk, name, 'lib', nd ? 'ndarray.js' : 'index.js' );
};
for ( const c of CASES ) {
	const run = async ( load ) => {
		const fns = [];
		for ( const r of c.routines ) {
			fns.push( ( await import( pathToFileURL( load( r ) ) ) ).default );
		}
		return JSON.stringify( ( 0, eval )( c.body )( ...fns ) );
	};
	const want = await run( sourceOf );
	const got = await run( ( r ) => fileOf( './' + r ) );
	if ( got !== want ) {
		fail( `case ${c.routines.join( '+' )}: dist/esm ${got} !== lib ${want}` );
	}
}

console.log( `esm: ${files} files; ${loaded} subpaths and the barrel (${Object.keys( barrel ).length} exports) load in Node; ${CASES.length} cases compared with lib/` );
if ( errors.length ) {
	errors.slice( 0, 50 ).forEach( ( e ) => console.error( `FAIL ${e}` ) );
	console.error( `${errors.length} problem(s)` );
	process.exit( 1 );
}
console.log( 'dist/esm OK' );
