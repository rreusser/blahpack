#!/usr/bin/env node

/**
* Finds the `Math.max` and `Math.min` calls that take floating-point values
* (CONVENTIONS X9, ticket 0058).
*
* Fortran's MAX and MIN with a NaN argument are processor dependent. gfortran
* leaves the choice to its optimizer, and on the platform that produces the
* reference fixtures nearly every floating-point MAX and MIN compiles to
* `fmaxnm`/`fminnm`, which return the other argument when one is NaN. The
* library follows that rule everywhere: a floating-point MAX or MIN is
* `maxnum`/`minnum` from `lib/util.js`. `Math.max`/`Math.min` propagate NaN, so
* they stay only where every argument is an integer (dimensions, indices,
* workspace sizes), where NaN cannot occur.
*
* Which arguments are floating point is not visible in the JS, so this check
* watches it: it runs each module's tests with every `Math.max(`/`Math.min(`
* in the module's `lib/base.js` routed through a recorder
* (bin/minmax-sites-loader.mjs), and reports each call site that ever received
* an argument that is not an integer. A site the tests never reach is not
* reported; the coverage gate (bin/coverage.mjs) is what makes sites reached.
*
* A site may keep `Math.max`/`Math.min` with floating-point arguments only where
* the helper measurably slows a hot loop. Such a site is listed in
* test/minmax-builtin.json with the benchmark that shows it, and the module's
* README notes the divergence.
*
* Usage:
*   node bin/minmax-sites.mjs <routine> [<routine> ...]
*   node bin/minmax-sites.mjs --all | --changed [--base <ref>]
*   --check      exit 1 if a floating-point site is not listed, or a listed site is stale
*   --json       print the results as JSON
*   --no-cache, --jobs <n>   as for the other corpus checks (bin/lib/corpus.mjs)
*/

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { moduleDir, selectRoutines, testConcurrency, isWorker, workerMain, runCorpus } from './lib/corpus.mjs';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const ENTRY = fileURLToPath( import.meta.url );
const LOADER = path.join( ROOT, 'bin', 'minmax-sites-loader.mjs' );
const ALLOW_PATH = path.join( ROOT, 'test', 'minmax-builtin.json' );
const TIMEOUT_MS = 600000;

/**
* Runs a module's tests with its `Math.max`/`Math.min` calls recorded.
*
* @private
* @param {string} routine - routine name
* @returns {Object} result: the sites that received a non-integer argument
*/
/**
* Returns the lines of `file` that reference `Math.max`/`Math.min` other than as the callee of a call.
*
* @private
* @param {string} file - path
* @returns {Array<number>} 1-based line numbers
*/
function indirectUses( file ) {
	if ( !fs.existsSync( file ) ) {
		return [];
	}
	// Blank out comments, keeping newlines so offsets map to the same lines.
	const src = fs.readFileSync( file, 'utf8' ).replace( /\/\*[\s\S]*?\*\/|\/\/[^\n]*/g, ( c ) => c.replace( /[^\n]/g, ' ' ) );
	const lines = [];
	for ( const m of src.matchAll( /\bMath\.(max|min)\b(?!\s*\()/g ) ) {
		lines.push( src.slice( 0, m.index ).split( '\n' ).length );
	}
	return lines;
}

function analyze( routine ) {
	const dir = moduleDir( routine );
	if ( !dir ) {
		return { 'routine': routine, 'error': 'no module' };
	}
	const indirect = indirectUses( path.join( dir, 'lib', 'base.js' ) );
	if ( indirect.length ) {
		return { 'routine': routine, 'error': 'Math.max/Math.min referenced other than in a direct call (line ' + indirect.join( ', ' ) + '): an alias such as `const max = Math.max;` hides its calls from this check; call Math.max/Math.min directly' };
	}
	const tdir = path.join( dir, 'test' );
	if ( !fs.existsSync( tdir ) ) {
		return { 'routine': routine, 'sites': [] };
	}
	const files = fs.readdirSync( tdir ).filter( ( f ) => /^test.*\.js$/.test( f ) ).map( ( f ) => path.join( tdir, f ) );
	const tmp = fs.mkdtempSync( path.join( os.tmpdir(), 'minmax-' ) );
	const out = path.join( tmp, 'counts.jsonl' );
	fs.writeFileSync( out, '' );
	const env = Object.assign( {}, process.env, {
		'MINMAX_LIB': pathToFileURL( path.join( dir, 'lib' ) ).href + '/',
		'MINMAX_OUT': out
	});
	env.NODE_OPTIONS = ( ( env.NODE_OPTIONS || '' ) + ' --import=' + pathToFileURL( LOADER ).href ).trim();
	const r = spawnSync( process.execPath, [ '--test', ...testConcurrency(), '--test-reporter=dot', ...files ], { 'cwd': ROOT, 'timeout': TIMEOUT_MS, 'encoding': 'utf8', 'env': env } );
	const counts = {};
	for ( const line of fs.readFileSync( out, 'utf8' ).split( '\n' ) ) {
		if ( !line ) {
			continue;
		}
		for ( const [ id, c ] of Object.entries( JSON.parse( line ) ) ) {
			const t = counts[ id ] || ( counts[ id ] = [ 0, 0 ] );
			t[ 0 ] += c[ 0 ];
			t[ 1 ] += c[ 1 ];
		}
	}
	fs.rmSync( tmp, { 'recursive': true, 'force': true } );
	if ( r.error && r.error.code === 'ETIMEDOUT' ) {
		return { 'routine': routine, 'error': 'tests timed out' };
	}
	if ( r.status !== 0 ) {
		return { 'routine': routine, 'error': 'tests failed under the recorder' };
	}
	const rel = path.relative( ROOT, path.join( dir, 'lib' ) );
	const sites = Object.entries( counts ).filter( ( [ , c ] ) => c[ 1 ] > 0 ).map( ( [ id, c ] ) => ( { 'site': rel + '/' + id, 'calls': c[ 0 ], 'nonInteger': c[ 1 ] } ) );
	sites.sort( ( a, b ) => a.site.localeCompare( b.site, 'en', { 'numeric': true } ) );
	return { 'routine': routine, 'reached': Object.keys( counts ).length, 'sites': sites };
}

/**
* Returns the source text at a site id (`<file>:<line>:<column>`).
*
* @private
* @param {string} site - site id
* @returns {string} the call's line, trimmed
*/
function lineAt( site ) {
	const m = site.match( /^(.*):(\d+):(\d+)$/ );
	const lines = fs.readFileSync( path.join( ROOT, m[ 1 ] ), 'utf8' ).split( '\n' );
	return ( lines[ +m[ 2 ] - 1 ] || '' ).trim();
}

/**
* Keys an allow-list entry by file and line text, so it survives edits elsewhere in the file.
*
* @private
* @param {string} site - site id
* @returns {string} key
*/
function allowKey( site ) {
	return site.replace( /:\d+:\d+$/, '' ) + '#' + lineAt( site );
}

async function main( argv ) {
	const asJson = argv.includes( '--json' );
	const check = argv.includes( '--check' );
	const routines = selectRoutines( argv, 'minmax-sites' );
	if ( routines === null ) {
		process.exitCode = 2;
		return;
	}
	if ( !asJson && argv.includes( '--changed' ) ) {
		console.log( 'Changed modules: ' + ( routines.length ? routines.join( ' ' ) : '(none)' ) );
	}
	const allow = fs.existsSync( ALLOW_PATH ) ? JSON.parse( fs.readFileSync( ALLOW_PATH, 'utf8' ) ) : {};
	const all = await runCorpus( { 'tool': 'minmax-sites', 'entry': ENTRY, 'extraFiles': [ LOADER ], 'routines': routines, 'argv': argv } );
	const errors = all.filter( ( r ) => r.error ).map( ( r ) => r.routine + ': ' + r.error );
	const flagged = [];
	const used = new Set();
	for ( const r of all ) {
		for ( const s of r.sites || [] ) {
			const key = allowKey( s.site );
			if ( allow[ key ] ) {
				used.add( key );
				continue;
			}
			flagged.push( Object.assign( { 'line': lineAt( s.site ) }, s ) );
		}
	}
	const dirs = routines.map( ( r ) => moduleDir( r ) ).filter( Boolean ).map( ( d ) => path.relative( ROOT, d ) + '/' );
	const stale = Object.keys( allow ).filter( ( k ) => !k.startsWith( '_' ) && dirs.some( ( d ) => k.startsWith( d ) ) && !used.has( k ) );
	if ( asJson ) {
		console.log( JSON.stringify( { 'flagged': flagged, 'stale': stale, 'errors': errors }, null, 1 ) );
	} else {
		errors.forEach( ( e ) => console.log( 'ERROR  ' + e ) );
		flagged.forEach( ( s ) => console.log( 'FLOAT  ' + s.site + '  (' + s.nonInteger + ' of ' + s.calls + ' calls)  ' + s.line ) );
		stale.forEach( ( k ) => console.log( 'stale test/minmax-builtin.json entry (the site no longer takes floating-point values, or its line changed): ' + k ) );
		const reached = all.reduce( ( n, r ) => n + ( r.reached || 0 ), 0 );
		console.log( '\n' + all.length + ' modules, ' + reached + ' Math.max/Math.min sites reached, ' + flagged.length + ' with floating-point arguments, ' + stale.length + ' stale entries' );
		if ( check && flagged.length ) {
			console.log( 'A floating-point MAX or MIN is maxnum/minnum from lib/util.js (CONVENTIONS X9): gfortran returns the other argument when one is NaN; Math.max/Math.min return NaN.' );
		}
	}
	if ( check && ( flagged.length || stale.length || errors.length ) ) {
		process.exitCode = 1;
	}
}

if ( import.meta.url === pathToFileURL( process.argv[ 1 ] ).href ) {
	if ( isWorker() ) {
		workerMain( analyze );
	} else {
		main( process.argv.slice( 2 ) );
	}
}

export { analyze };
