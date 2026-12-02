#!/usr/bin/env node

/**
* Builds the code the npm package publishes (ticket 0112): `dist/esm/`, one
* bundle with code splitting over every public entry point (the root barrel,
* each `./<pkg>/<routine>` and `./<pkg>/<routine>/ndarray`), minified, with
* source maps that embed the original sources.
*
* Everything the modules import, the stdlib code they use included, is in the
* output, so an install pulls in no stdlib package (only `@stdlib/types`, for
* the declarations). Code shared between entry points (stdlib's
* Complex128Array, dgemm, dlamch, …) is in shared chunks once, so importing two
* routines loads it once and the barrel and a subpath give the same function.
*
* Layout: `dist/esm/index.js`, `dist/esm/<pkg>/<routine>.js`,
* `dist/esm/<pkg>/<routine>/ndarray.js`, `dist/esm/chunks/*.js`, each with its
* `.map`. `package.json` `exports` names them as each subpath's `default`
* (bin/gen-exports.js). Run by `prepack`; checked by bin/check-esm.mjs.
*
* Usage:
*   node bin/build-esm.mjs [--out <dir>]     (default: dist/esm)
*/

import fs from 'node:fs';
import path from 'node:path';
import { build } from 'esbuild';

const ROOT = path.resolve( import.meta.dirname, '..' );
const args = process.argv.slice( 2 );
const OUT = path.resolve( ROOT, ( args.indexOf( '--out' ) >= 0 ) ? args[ args.indexOf( '--out' ) + 1 ] : path.join( 'dist', 'esm' ) );
const pkg = JSON.parse( fs.readFileSync( path.join( ROOT, 'package.json' ), 'utf8' ) );

// Entries: the JS source of every exported subpath, named by the subpath:
// `.` is the root barrel, `./<pkg>/<routine>` its lib/index.js and
// `./<pkg>/<routine>/ndarray` its lib/ndarray.js.
function sourceOf( sub ) {
	if ( sub === '.' ) {
		return 'index.js';
	}
	const m = /^\.\/(\w+)\/(\w+)(\/ndarray)?$/.exec( sub );
	return m ? `lib/${m[ 1 ]}/${m[ 2 ]}/lib/${m[ 3 ] ? 'ndarray' : 'index'}.js` : null;
}
const entries = {};
for ( const sub of Object.keys( pkg.exports ) ) {
	const src = sourceOf( sub );
	if ( src ) {
		entries[ ( sub === '.' ) ? 'index' : sub.slice( 2 ) ] = path.join( ROOT, src );
	}
}

fs.rmSync( OUT, { recursive: true, force: true } );
const t0 = Date.now();
await build( {
	entryPoints: entries,
	outdir: OUT,
	bundle: true,
	splitting: true,
	format: 'esm',
	platform: 'neutral',
	mainFields: [ 'module', 'main' ],
	target: 'es2020',
	minify: true,
	sourcemap: 'external',
	sourcesContent: true,
	chunkNames: 'chunks/[hash]',
	legalComments: 'none',
	banner: { js: `/*! ${pkg.name} ${pkg.version} | MIT | ${pkg.homepage} | bundles stdlib (Apache-2.0): see dist/THIRD_PARTY_LICENSES.txt */` },
	logLevel: 'error'
} );
let files = 0;
let code = 0;
let maps = 0;
for ( const f of fs.readdirSync( OUT, { recursive: true } ) ) {
	const p = path.join( OUT, f );
	if ( !fs.statSync( p ).isFile() ) {
		continue;
	}
	files += 1;
	if ( f.endsWith( '.map' ) ) {
		maps += fs.statSync( p ).size;
	} else {
		code += fs.statSync( p ).size;
	}
}
const mb = ( n ) => `${( n / 1e6 ).toFixed( 1 )} MB`;
console.log( `build-esm: ${Object.keys( entries ).length} entry points, ${files} files (code ${mb( code )}, maps ${mb( maps )}) → ${path.relative( ROOT, OUT )}/ in ${Date.now() - t0} ms` );
