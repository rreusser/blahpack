/**
* Preloaded (`--import`) by `bin/fixture-use.mjs` into a module's test run
* (ticket 0048). Records every fixture file the tests open: a JSON module
* imported or required (`import x from './fixtures/a.json' with { type:
* 'json' }`), and a file read through `fs` (`readFileSync` of a `.jsonl` or
* a per-case `.json`). Each process writes the absolute paths it saw to
* `FIXTURE_OUT/<pid>.json` at exit.
*
* With `FIXTURE_JSONL` set (the routine's global `.jsonl`), it also records
* which of that file's cases a test uses: `JSON.parse` returns each parsed
* case whose `name` the file holds as a proxy, and reading any field but
* `name` marks the case used. A test that only filters or finds by name
* does not.
*/

import fs from 'node:fs';
import path from 'node:path';
import { registerHooks, syncBuiltinESMExports } from 'node:module';
import { fileURLToPath } from 'node:url';

const OUT = process.env.FIXTURE_OUT;
const seen = new Set();
const used = new Set();
const CASES = new Set();
if ( OUT && process.env.FIXTURE_JSONL ) {
	for ( const line of fs.readFileSync( process.env.FIXTURE_JSONL, 'utf8' ).split( '\n' ) ) {
		const m = line.match( /"name"\s*:\s*"([^"]*)"/ );
		if ( m ) {
			CASES.add( m[ 1 ] );
		}
	}
}

function track( v ) {
	if ( !v || typeof v !== 'object' || Array.isArray( v ) || typeof v.name !== 'string' || !CASES.has( v.name ) ) {
		return v;
	}
	const name = v.name;
	return new Proxy( v, {
		'get': function get( t, k, r ) {
			if ( k !== 'name' && typeof k === 'string' ) {
				used.add( name );
			}
			return Reflect.get( t, k, r );
		}
	});
}

function note( p ) {
	if ( typeof p !== 'string' ) {
		return;
	}
	if ( /\/fixtures\//.test( p ) ) {
		seen.add( path.resolve( p ) );
	}
}

if ( OUT ) {
	registerHooks({
		'load': function load( url, context, next ) {
			if ( url.startsWith( 'file:' ) ) {
				note( fileURLToPath( url ) );
			}
			return next( url, context );
		}
	});
	const wrap = ( obj, name ) => {
		const orig = obj[ name ];
		obj[ name ] = function wrapped( p, ...rest ) {
			note( ( p instanceof URL ) ? fileURLToPath( p ) : p );
			return orig.call( this, p, ...rest );
		};
	};
	wrap( fs, 'readFileSync' );
	wrap( fs, 'readFile' );
	wrap( fs, 'createReadStream' );
	wrap( fs, 'openSync' );
	wrap( fs.promises, 'readFile' );
	if ( CASES.size ) {
		const parse = JSON.parse;
		JSON.parse = function trackedParse( ...args ) {
			const v = parse.apply( this, args );
			return Array.isArray( v ) ? v.map( track ) : track( v );
		};
	}
	syncBuiltinESMExports(); // `import { readFileSync } from 'node:fs'` sees the wrapper too
	process.on( 'exit', () => {
		try {
			fs.writeFileSync( path.join( OUT, process.pid + '.json' ), JSON.stringify( { 'files': [ ...seen ], 'cases': [ ...used ] } ) );
		} catch ( e ) {
			// The output directory is gone: the parent stopped waiting.
		}
	});
}
