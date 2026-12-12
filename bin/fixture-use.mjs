#!/usr/bin/env node

/**
* Fixture use (ticket 0048): which of a module's reference cases its tests
* actually use. Runs the module's tests with test/harness/fixture-record.mjs
* preloaded, which records every fixture file opened (JSON imports, requires
* and `fs` reads) and every case of the routine's global JSONL
* (`test/fixtures/<routine>.jsonl`) a test reads a field of. Reports:
*
* -   unused JSONL cases: a case no test reads, through the JSONL or through
*     a loaded per-module copy (`lib/<pkg>/<routine>/test/fixtures/**.json`).
* -   unused files: a per-module fixture file no test opens whose case the
*     JSONL does not have.
* -   duplicates: a per-module file no test opens that copies a case the tests
*     use through the JSONL. Informational: the file is redundant.
*
* Usage:
*   node bin/fixture-use.mjs <routine> [...] [--check] [--json] [--verbose] [--update-baseline]
*   node bin/fixture-use.mjs --all [--check] [--json]
*   node bin/fixture-use.mjs --changed [--base <ref>] [--check] [--json]
*
* Results are cached per module (bin/lib/corpus.mjs; `--no-cache`, `--jobs <n>`).
*
* `--check` exits 1 when a module's tests fail, or it has an unused case or
* file that the baseline (test/fixture-use.baseline.json) does not list, or
* the baseline lists one that is now used (delete it from the baseline).
*/

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { ROOT, moduleDir, selectRoutines, testConcurrency, isWorker, workerMain, runCorpus } from './lib/corpus.mjs';

const ENTRY = fileURLToPath( import.meta.url );
const RECORDER = path.join( ROOT, 'test', 'harness', 'fixture-record.mjs' );

function walk( dir ) {
	if ( !fs.existsSync( dir ) ) {
		return [];
	}
	return fs.readdirSync( dir, { 'withFileTypes': true } ).flatMap( ( e ) => ( e.isDirectory() ? walk( path.join( dir, e.name ) ) : ( /\.json$/.test( e.name ) ? [ path.join( dir, e.name ) ] : [] ) ) );
}

// Case names of a JSON fixture file (one case, or an array of named cases).
function namesOf( file ) {
	try {
		const d = JSON.parse( fs.readFileSync( file, 'utf8' ) );
		const list = Array.isArray( d ) ? d : [ d ];
		return list.map( ( c ) => ( c && typeof c === 'object' ) ? c.name : void 0 ).filter( ( n ) => typeof n === 'string' );
	} catch ( e ) {
		return [];
	}
}

function jsonlNames( file ) {
	const out = new Set();
	for ( const line of fs.readFileSync( file, 'utf8' ).split( '\n' ) ) {
		if ( !line.trim() ) {
			continue;
		}
		try {
			const c = JSON.parse( line );
			if ( c && typeof c.name === 'string' ) {
				out.add( c.name );
			}
		} catch ( e ) {
			// A line the Fortran writer broke (a NaN): no name to match.
		}
	}
	return out;
}

/**
* Checks one module.
*
* @param {string} dir - module directory
* @returns {Object} report
*/
function fixtureUse( dir ) {
	const routine = path.basename( dir );
	const fixDir = path.join( dir, 'test', 'fixtures' );
	const files = walk( fixDir ).sort();
	const jsonl = path.join( ROOT, 'test', 'fixtures', routine + '.jsonl' );
	const report = { 'routine': routine, 'fixtures': files.length, 'loaded': 0, 'jsonl': fs.existsSync( jsonl ), 'jsonlLoaded': false, 'duplicate': [], 'unused': [] };
	if ( !files.length && !report.jsonl ) {
		return report;
	}
	const testDir = path.join( dir, 'test' );
	const tests = fs.readdirSync( testDir ).filter( ( f ) => /^test.*\.js$/.test( f ) ).map( ( f ) => path.join( testDir, f ) );
	const out = fs.mkdtempSync( path.join( os.tmpdir(), 'fixture-use-' ) );
	const env = Object.assign( {}, process.env, {
		'NODE_OPTIONS': ( ( process.env.NODE_OPTIONS || '' ).replace( /--experimental-test-coverage/g, '' ) + ' --import=' + pathToFileURL( RECORDER ).href ).trim(),
		'FIXTURE_OUT': out,
		'FIXTURE_JSONL': report.jsonl ? jsonl : ''
	});
	delete env.NODE_TEST_CONTEXT;
	const res = spawnSync( process.execPath, [ '--test', ...testConcurrency(), '--test-reporter=dot', ...tests ], { 'cwd': ROOT, 'env': env, 'encoding': 'utf8', 'timeout': 600000 } );
	const loaded = new Set();
	const usedCases = new Set();
	for ( const f of fs.readdirSync( out ) ) {
		const d = JSON.parse( fs.readFileSync( path.join( out, f ), 'utf8' ) );
		d.files.forEach( ( p ) => loaded.add( p ) );
		d.cases.forEach( ( n ) => usedCases.add( n ) );
	}
	fs.rmSync( out, { 'recursive': true, 'force': true } );
	if ( res.error || res.status !== 0 ) {
		report.error = res.error ? String( res.error.message ) : 'the tests fail (exit ' + res.status + '); counts would be wrong';
		return report;
	}
	report.jsonlLoaded = loaded.has( jsonl );
	const known = report.jsonl ? jsonlNames( jsonl ) : new Set();
	// A case is used through the JSONL, or through a loaded per-module copy.
	files.filter( ( f ) => loaded.has( f ) ).forEach( ( f ) => namesOf( f ).forEach( ( n ) => usedCases.add( n ) ) );
	report.unusedCases = [ ...known ].filter( ( n ) => !usedCases.has( n ) );
	for ( const f of files ) {
		if ( loaded.has( f ) ) {
			report.loaded += 1;
			continue;
		}
		const names = namesOf( f );
		if ( names.length === 0 || !names.every( ( n ) => known.has( n ) ) ) {
			report.unused.push( path.relative( fixDir, f ) ); // a case only this file holds
		} else if ( names.every( ( n ) => usedCases.has( n ) ) ) {
			report.duplicate.push( path.relative( fixDir, f ) ); // a copy of a case the tests use
		}
		// Otherwise a copy of an unused JSONL case, which `unusedCases` reports.
	}
	return report;
}

const BASELINE = path.join( ROOT, 'test', 'fixture-use.baseline.json' );

// A module's unused entries: JSONL case names, and `fixtures/<file>` paths.
function entries( r ) {
	return r.unusedCases.concat( r.unused.map( ( f ) => 'fixtures/' + f ) );
}

function readBaseline() {
	return fs.existsSync( BASELINE ) ? JSON.parse( fs.readFileSync( BASELINE, 'utf8' ) ) : {};
}

async function main() {
	const argv = process.argv.slice( 2 );
	const flag = ( f ) => argv.includes( f );
	const routines = selectRoutines( argv, 'fixture-use' );
	if ( routines === null ) {
		process.exit( 2 );
	}
	const results = ( await runCorpus( { 'tool': 'fixture-use', 'entry': ENTRY, 'extraFiles': [ RECORDER ], 'env': [], 'routines': routines, 'argv': argv } ) ).map( ( r ) => Object.assign( { 'duplicate': [], 'unused': [], 'unusedCases': [], 'fixtures': 0, 'loaded': 0 }, r ) );
	const baseline = readBaseline();
	if ( flag( '--update-baseline' ) ) {
		for ( const r of results ) {
			const e = entries( r );
			if ( e.length && !r.error ) {
				baseline[ r.routine ] = e.sort();
			} else if ( !r.error ) {
				delete baseline[ r.routine ];
			}
		}
		const sorted = {};
		Object.keys( baseline ).sort().forEach( ( k ) => { sorted[ k ] = baseline[ k ]; } );
		fs.writeFileSync( BASELINE, JSON.stringify( sorted, null, '\t' ) + '\n' );
	}
	const failures = [];
	for ( const r of results ) {
		const known = new Set( baseline[ r.routine ] || [] );
		const e = entries( r );
		r.fresh = e.filter( ( x ) => !known.has( x ) );
		r.stale = r.error ? [] : [ ...known ].filter( ( x ) => !e.includes( x ) );
		if ( r.error || r.fresh.length || r.stale.length ) {
			failures.push( r );
		}
	}
	if ( flag( '--json' ) ) {
		console.log( JSON.stringify( results, null, 1 ) );
	} else {
		results.forEach( ( r ) => {
			if ( r.error ) {
				console.log( 'ERROR      ' + r.routine + ': ' + r.error );
			}
			if ( r.fresh.length ) {
				console.log( 'UNUSED     ' + r.routine + ': ' + r.fresh.join( ', ' ) );
			}
			if ( r.stale.length ) {
				console.log( 'STALE      ' + r.routine + ': now used, delete from test/fixture-use.baseline.json: ' + r.stale.join( ', ' ) );
			}
			if ( flag( '--verbose' ) && r.duplicate.length ) {
				console.log( 'DUPLICATE  ' + r.routine + ': ' + r.duplicate.join( ', ' ) + ' (copies of cases the tests read from ' + r.routine + '.jsonl)' );
			}
		});
		const sum = ( k ) => results.reduce( ( s, r ) => s + r[ k ].length, 0 );
		console.log( '\n' + results.length + ' modules: ' + ( sum( 'unusedCases' ) + sum( 'unused' ) ) + ' unused cases (' + results.reduce( ( s, r ) => s + ( baseline[ r.routine ] || [] ).length, 0 ) + ' in the baseline), ' + sum( 'duplicate' ) + ' duplicate files; ' + failures.length + ' modules failing' );
	}
	if ( flag( '--check' ) && failures.length ) {
		process.exit( 1 );
	}
}

if ( isWorker() ) {
	workerMain( ( r ) => fixtureUse( moduleDir( r ) ) );
} else {
	main();
}
