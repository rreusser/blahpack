/**
* Tests of ticket-id allocation and collision handling in bin/tickets.js
* (tickets 0050, 0122), in throwaway git repositories that hold a copy of the
* script. The scenario of ticket 0122: two branches fork from the same main
* and each open a ticket; one merges, and the other's CI ran before that, so
* nothing per-branch saw the collision.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { execFileSync, spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const BIN = path.join( path.dirname( fileURLToPath( import.meta.url ) ), '..' );

function ticket( id, title, body ) {
	return `---\nid: ${id}\ntitle: ${title}\nstatus: open\narea: tickets\nopened: 2026-11-28\n---\n\n## Problem\n\n${body || 'P.'}\n\n## Evidence\n\nE.\n\n## Reproduce\n\n\`\`\`bash\ntrue\n\`\`\`\n`;
}

function repo() {
	const dir = fs.mkdtempSync( path.join( os.tmpdir(), 'tickets-test-' ) );
	// A fixed identity for every git call: CI runners have none, so a commit or merge would fail there.
	const ident = { 'GIT_AUTHOR_NAME': 't', 'GIT_AUTHOR_EMAIL': 't@t', 'GIT_COMMITTER_NAME': 't', 'GIT_COMMITTER_EMAIL': 't@t' };
	const git = ( ...args ) => execFileSync( 'git', args, { 'cwd': dir, 'encoding': 'utf8', 'env': Object.assign( {}, process.env, ident ), 'stdio': [ 'ignore', 'pipe', 'pipe' ] } );
	const put = ( rel, text ) => {
		fs.mkdirSync( path.dirname( path.join( dir, rel ) ), { 'recursive': true } );
		fs.writeFileSync( path.join( dir, rel ), text );
	};
	const commit = ( msg ) => {
		git( 'add', '-A' );
		git( 'commit', '-q', '-m', msg );
	};
	const tickets = ( ...args ) => {
		const env = Object.assign( {}, process.env );
		delete env.CI;
		delete env.TICKETS_BASE;
		const r = spawnSync( 'node', [ 'bin/tickets.js', ...args ], { 'cwd': dir, 'encoding': 'utf8', env } );
		return { 'status': r.status, 'out': r.stdout + r.stderr };
	};
	git( 'init', '-q', '-b', 'main' );
	fs.mkdirSync( path.join( dir, 'bin' ) );
	fs.copyFileSync( path.join( BIN, 'tickets.js' ), path.join( dir, 'bin', 'tickets.js' ) );
	fs.copyFileSync( path.join( BIN, 'tickets-coverage.js' ), path.join( dir, 'bin', 'tickets-coverage.js' ) );
	put( 'tickets/0001-first-problem-exists.md', ticket( '0001', 'First problem exists' ) );
	commit( 'main: 0001' );
	// `origin/main` as a fetched remote-tracking ref, without a remote.
	git( 'update-ref', 'refs/remotes/origin/main', 'HEAD' );
	return { dir, git, put, commit, tickets, 'cleanup': () => fs.rmSync( dir, { 'recursive': true, 'force': true } ) };
}

// Branch `name` off main with ticket 0002, published as refs/remotes/origin/<name>.
function branchWith0002( r, name, title, extra ) {
	r.git( 'checkout', '-q', '-b', name, 'main' );
	r.put( `tickets/0002-${name}-problem.md`, ticket( '0002', title ) );
	if ( extra ) {
		r.put( extra[ 0 ], extra[ 1 ] );
	}
	r.commit( `${name}: 0002` );
	r.git( 'update-ref', `refs/remotes/origin/${name}`, 'HEAD' );
}

test( 'new: allocates past a pushed, unmerged branch, not only origin/main (ticket 0122)', () => {
	const r = repo();
	try {
		branchWith0002( r, 'a', 'Branch a problem exists' );
		r.git( 'checkout', '-q', '-b', 'b', 'main' );
		const res = r.tickets( 'new', 'Branch b problem exists', '--reviewed' );
		assert.equal( res.status, 0, res.out );
		assert.match( res.out, /tickets\/0003-branch-b-problem-exists\.md/ );
	} finally {
		r.cleanup();
	}
});

test( 'collisions: a PR checked green before the other merged fails against the new main (ticket 0122)', () => {
	const r = repo();
	try {
		branchWith0002( r, 'a', 'Branch a problem exists' );
		branchWith0002( r, 'b', 'Branch b problem exists' );
		// Before a merges, b is clean against main (as its CI saw it) but warned about a.
		let res = r.tickets( 'collisions' );
		assert.equal( res.status, 0, res.out );
		assert.match( res.out, /0002 was also created on origin\/a .*whichever merges second/ );
		// a merges: main moves.
		r.git( 'checkout', '-q', 'main' );
		r.git( 'merge', '-q', '--no-ff', '-m', 'merge a', 'a' );
		r.git( 'update-ref', 'refs/remotes/origin/main', 'HEAD' );
		// What tickets-main.yml runs for each open PR head when main moves.
		res = r.tickets( 'collisions', 'refs/remotes/origin/b' );
		assert.equal( res.status, 1, res.out );
		assert.match( res.out, /refs\/remotes\/origin\/b: tickets\/0002-b-problem\.md: id 0002 was also created on origin\/main as tickets\/0002-a-problem\.md/ );
		// The merged branch itself is not a collision.
		res = r.tickets( 'collisions', 'refs/remotes/origin/a' );
		assert.equal( res.status, 0, res.out );
	} finally {
		r.cleanup();
	}
});

test( 'collisions: retitling a ticket that main has is not a collision', () => {
	const r = repo();
	try {
		r.git( 'checkout', '-q', '-b', 'c', 'main' );
		r.git( 'mv', 'tickets/0001-first-problem-exists.md', 'tickets/0001-first-problem-is-retitled.md' );
		r.commit( 'retitle' );
		const res = r.tickets( 'collisions', 'c' );
		assert.equal( res.status, 0, res.out );
	} finally {
		r.cleanup();
	}
});

test( 'renumber: moves the branch ticket and only the references the branch added', () => {
	const r = repo();
	try {
		// main gains its own 0002, cited in a doc.
		r.put( 'docs/notes.md', 'Main cites ticket 0001.\n' );
		r.commit( 'docs' );
		branchWith0002( r, 'a', 'Branch a problem exists', [ 'docs/notes.md', 'Main cites ticket 0001.\nMain cites ticket 0002 too.\n' ] );
		r.git( 'checkout', '-q', 'main' );
		r.git( 'merge', '-q', '--no-ff', '-m', 'merge a', 'a' );
		r.git( 'update-ref', 'refs/remotes/origin/main', 'HEAD' );
		// Branch b forked before a merged, then merged main in.
		r.git( 'checkout', '-q', '-b', 'b', 'HEAD~1' );
		r.put( 'tickets/0002-b-problem.md', ticket( '0002', 'Branch b problem exists', 'See tickets 0001, 0002 and tickets/0002-b-problem.md.' ) );
		r.put( 'bin/checks.json', '{ "x": { "kind": "ticket", "ticket": "0002" } }\n' );
		r.put( 'docs/notes.md', 'Main cites ticket 0001.\nBranch b cites ticket 0002 (tickets 0001–0002).\n' );
		r.commit( 'b: 0002' );
		r.git( 'merge', '-q', '-m', 'merge main', 'origin/main', '-X', 'ours' );
		r.put( 'docs/notes.md', 'Main cites ticket 0001.\nMain cites ticket 0002 too.\nBranch b cites ticket 0002 (tickets 0001–0002).\n' );
		let res = r.tickets( 'collisions' );
		assert.equal( res.status, 1, res.out );
		res = r.tickets( 'renumber', '0002' );
		assert.equal( res.status, 0, res.out );
		assert.ok( fs.existsSync( path.join( r.dir, 'tickets/0003-b-problem.md' ) ) );
		assert.ok( fs.existsSync( path.join( r.dir, 'tickets/0002-a-problem.md' ) ) );
		const moved = fs.readFileSync( path.join( r.dir, 'tickets/0003-b-problem.md' ), 'utf8' );
		assert.match( moved, /^---\nid: 0003\n/ );
		assert.match( moved, /See tickets 0001, 0003 and tickets\/0003-b-problem\.md\./ );
		assert.equal( fs.readFileSync( path.join( r.dir, 'docs/notes.md' ), 'utf8' ), 'Main cites ticket 0001.\nMain cites ticket 0002 too.\nBranch b cites ticket 0003 (tickets 0001–0002).\n' );
		assert.match( res.out, /docs\/notes\.md:3: 0002 lies inside an id range/ );
		assert.match( fs.readFileSync( path.join( r.dir, 'bin/checks.json' ), 'utf8' ), /"ticket": "0003"/ );
		res = r.tickets( 'collisions' );
		assert.equal( res.status, 0, res.out );
		// main's ticket is not the branch's to renumber.
		assert.equal( r.tickets( 'renumber', '0002' ).status, 1 );
	} finally {
		r.cleanup();
	}
});
