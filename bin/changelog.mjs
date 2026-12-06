#!/usr/bin/env node

/**
* The changelog gate and release tool (CONVENTIONS R1–R3; docs/changelog.md).
*
* Usage:
*   node bin/changelog.mjs lint
*       CHANGELOG.md has the documented shape, and no entry talks about the
*       project's tooling (R2, R3). CI runs it on every push.
*
*   PR_BODY=... node bin/changelog.mjs pr [--base <ref>] [--body-file <path>]
*       `lint`, plus R1: when the changes since the merge-base with `<ref>`
*       (default origin/main; committed, uncommitted and untracked) reach the
*       published package, CHANGELOG.md's `## [Unreleased]` section gains an
*       entry, or the change cuts a release, or the PR description (PR_BODY,
*       or --body-file) has a line `Changelog: none — <reason>`. CI runs it on
*       every pull request and whenever its description is edited.
*
*   node bin/changelog.mjs release <X.Y.Z> [--date YYYY-MM-DD]
*       Moves the Unreleased entries into `## [X.Y.Z] - <date>` (default
*       today, UTC) and sets package.json `version`.
*/

import fs from 'node:fs';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { lint, prCheck, release } from './lib/changelog.mjs';

const ROOT = path.join( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const LOG = path.join( ROOT, 'CHANGELOG.md' );
const PKG = path.join( ROOT, 'package.json' );

function die( msg ) {
	console.error( 'changelog: ' + msg );
	process.exit( 1 );
}

function opt( argv, name, dflt ) {
	const i = argv.indexOf( name );
	return ( i >= 0 && i + 1 < argv.length ) ? argv[ i + 1 ] : dflt;
}

function git( args ) {
	return spawnSync( 'git', args, { 'cwd': ROOT, 'encoding': 'utf8', 'maxBuffer': 1 << 28 } );
}

function show( rev, file ) {
	const r = git( [ 'show', rev + ':' + file ] );
	return r.status === 0 ? r.stdout : null;
}

function runLint() {
	if ( !fs.existsSync( LOG ) ) {
		die( 'CHANGELOG.md is missing' );
	}
	const errs = lint( fs.readFileSync( LOG, 'utf8' ) );
	errs.forEach( ( e ) => console.error( 'CHANGELOG.md ' + e ) );
	return errs.length === 0;
}

function runPr( argv ) {
	const lintOk = runLint();
	const base = opt( argv, '--base', 'origin/main' );
	const mb = git( [ 'merge-base', 'HEAD', base ] );
	if ( mb.status !== 0 ) {
		die( 'cannot find the merge-base with `' + base + '`; fetch it (CI needs full history) or pass --base <ref>' );
	}
	const rev = mb.stdout.trim();
	const files = git( [ 'diff', '--name-only', rev ] ).stdout.split( '\n' )
		.concat( git( [ 'ls-files', '--others', '--exclude-standard' ] ).stdout.split( '\n' ) )
		.filter( Boolean );
	const bodyFile = opt( argv, '--body-file', null );
	let body = '';
	if ( bodyFile !== null ) {
		body = fs.readFileSync( bodyFile, 'utf8' );
	} else if ( process.env.PR_BODY !== void 0 ) {
		body = process.env.PR_BODY;
	}
	const r = prCheck({
		files,
		'baseLog': show( rev, 'CHANGELOG.md' ),
		'headLog': fs.readFileSync( LOG, 'utf8' ),
		'basePkg': show( rev, 'package.json' ),
		'headPkg': fs.readFileSync( PKG, 'utf8' ),
		body
	});
	r.errs.forEach( ( e ) => console.error( 'changelog: ' + e ) );
	if ( r.facing.length === 0 ) {
		console.log( 'changelog: nothing this change touches reaches the published package; no entry needed' );
	} else if ( r.released.length ) {
		console.log( 'changelog: this change releases ' + r.released.join( ', ' ) );
	} else if ( r.added.length ) {
		console.log( 'changelog: ' + r.added.length + ' new Unreleased entr' + ( r.added.length === 1 ? 'y' : 'ies' ) + ':' );
		r.added.forEach( ( e ) => console.log( '  ' + e ) );
	} else if ( r.reason ) {
		// The opt-out is printed so it shows in the CI log next to what it covers.
		console.log( 'changelog: no entry; the PR description says: Changelog: none — ' + r.reason );
		console.log( '  covering ' + r.facing.length + ' change(s) to the published package, e.g. ' + r.facing.slice( 0, 3 ).join( '; ' ) );
	} else {
		console.error( 'changelog: this change reaches the published package:' );
		r.facing.slice( 0, 15 ).forEach( ( f ) => console.error( '  ' + f ) );
		if ( r.facing.length > 15 ) {
			console.error( '  ... and ' + ( r.facing.length - 15 ) + ' more' );
		}
		console.error( 'but adds no entry under `## [Unreleased]` in CHANGELOG.md.' );
		console.error( 'Add one (what a caller sees: docs/changelog.md), or, if no user of the package' );
		console.error( 'could notice the change (a refactor, a comment, JSDoc wording), put this line' );
		console.error( 'in the PR description:' );
		console.error( '  Changelog: none — <why no user would notice>' );
	}
	return lintOk && r.ok;
}

function runRelease( argv ) {
	const version = argv[ 0 ];
	if ( !version ) {
		die( 'usage: node bin/changelog.mjs release <X.Y.Z> [--date YYYY-MM-DD]' );
	}
	const date = opt( argv, '--date', new Date().toISOString().slice( 0, 10 ) );
	let out;
	try {
		out = release( fs.readFileSync( LOG, 'utf8' ), version, date );
	} catch ( e ) {
		die( e.message );
	}
	fs.writeFileSync( LOG, out );
	const pkg = fs.readFileSync( PKG, 'utf8' );
	fs.writeFileSync( PKG, pkg.replace( /^(\t|\s+)"version": "[^"]*"/m, '$1"version": "' + version + '"' ) );
	console.log( 'changelog: released ' + version + ' (' + date + '); package.json version set. Review, then commit.' );
	return runLint();
}

const [ cmd, ...rest ] = process.argv.slice( 2 );
let ok;
if ( cmd === 'lint' ) {
	ok = runLint();
} else if ( cmd === 'pr' ) {
	ok = runPr( rest );
} else if ( cmd === 'release' ) {
	ok = runRelease( rest );
} else {
	die( 'unknown command `' + cmd + '` (lint | pr | release)' );
}
process.exit( ok ? 0 : 1 );
