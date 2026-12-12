#!/usr/bin/env python3
"""Turns the opening of Schubert's String Quartet No. 14 in D minor, D. 810 ("Death and the Maiden"), first
movement, into the studio's demo song: apps/daw/web/score_d810.js.

Source: the OpenScore String Quartets edition (CC0), MusicXML file sq7397765.musicxml in
https://github.com/MALerLab/open-score-string-quartets (scores/Schubert,_Franz/String_Quartet_in_D_minor,_D.810,...).
Needs music21 (pip install music21).

    python3 d810_excerpt.py <sq7397765.musicxml> [last bar, default 60] [tempo, default 126]

What it keeps from the score, and how:
  - notes, with tied notes joined and double stops split into single notes; grace notes are left out
  - dynamics as note velocities (pp 0.06 ... ff 0.9: as wide as the bowed strings' bow speeds go); fz / sf as an accent on that note; fp as forte on
    that note and piano after it
  - crescendos and diminuendos (hairpins, and the words "cresc." / "dim.") as a ramp between the levels at
    their ends; a long note inside one gets a dynamics line that follows the ramp
  - staccato as half the written length; accents (>) a little louder
  - a fermata as one extra bar of held sound (the following bars move one bar later)
Vibrato is added by the studio itself (daw.js, demoSong), on the longer notes.
"""
import json, sys
import music21 as m21

PARTS = [('Violin I', 'violin'), ('Violin II', 'violin'), ('Viola', 'viola'), ('Cello', 'cello')]
LEVEL = {'ppp': 0.03, 'pp': 0.06, 'p': 0.18, 'mp': 0.32, 'mf': 0.48, 'f': 0.68, 'ff': 0.9, 'fff': 0.97}
ACCENTS = {'fz': 0.18, 'sf': 0.18, 'sfz': 0.18, 'rfz': 0.14, 'rf': 0.14, 'sfp': 0.18, 'fp': 0.0}
BPB = 4  # beats per bar: the movement is in 4/4 throughout


def main(path, last_bar, tempo):
    score = m21.converter.parse(path)
    end = last_bar * BPB
    parts = []
    fermatas = set()
    for (name, inst), part in zip(PARTS, score.parts):
        measures = list(part.getElementsByClass('Measure'))[:last_bar]  # the file holds all four movements
        notes, open_ties, dynamics, ramps, words = [], {}, [], [], []
        for m in measures:
            t0 = float(m.offset) - float(measures[0].offset)
            for e in m.flatten():
                t = t0 + float(e.offset)
                if isinstance(e, m21.dynamics.Dynamic):
                    dynamics.append((t, e.value))
                elif isinstance(e, m21.expressions.TextExpression):
                    w = e.content.strip().lower()
                    if w.startswith('cresc'): words.append((t, +1))
                    elif w.startswith('dim') or w.startswith('decresc'): words.append((t, -1))
                elif isinstance(e, (m21.note.Note, m21.chord.Chord)):
                    if e.duration.isGrace or float(e.quarterLength) == 0: continue
                    d = float(e.quarterLength)
                    if any(isinstance(x, m21.expressions.Fermata) for x in e.expressions): fermatas.add(t + d)
                    stacc = any(isinstance(a, (m21.articulations.Staccato, m21.articulations.Staccatissimo)) for a in e.articulations)
                    acc = any(isinstance(a, (m21.articulations.Accent, m21.articulations.StrongAccent)) for a in e.articulations)
                    for n in (e.notes if isinstance(e, m21.chord.Chord) else [e]):
                        p = n.pitch.midi
                        tie = n.tie.type if n.tie else (e.tie.type if e.tie else None)
                        if tie in ('stop', 'continue') and p in open_ties:
                            k = open_ties[p]
                            notes[k]['d'] = t + d - notes[k]['s']
                            if tie == 'stop': del open_ties[p]
                            continue
                        notes.append({'p': p, 's': t, 'd': d, 'stacc': stacc, 'acc': acc})
                        if tie == 'start': open_ties[p] = len(notes) - 1
                elif isinstance(e, m21.note.Rest):
                    if any(isinstance(x, m21.expressions.Fermata) for x in e.expressions): fermatas.add(t + float(e.quarterLength))
        # hairpins: the offsets of their first and last notes
        for sp in part.spanners:
            if isinstance(sp, (m21.dynamics.Crescendo, m21.dynamics.Diminuendo)):
                a, b = sp.getFirst(), sp.getLast()
                try:
                    ta = float(a.getOffsetInHierarchy(part)) - float(measures[0].offset)
                    tb = float(b.getOffsetInHierarchy(part)) - float(measures[0].offset) + float(b.quarterLength)
                except Exception:
                    continue
                if 0 <= ta < end: ramps.append((ta, min(tb, end), +1 if isinstance(sp, m21.dynamics.Crescendo) else -1))
        parts.append({'name': name, 'inst': inst, 'notes': [n for n in notes if n['s'] < end],
                      'dynamics': sorted(dynamics), 'ramps': ramps, 'words': words})

    # each part's loudness through time: steps at the dynamics, ramps over crescendos and diminuendos
    for P in parts:
        steps = []  # (time, level)
        for t, v in P['dynamics']:
            if v in LEVEL: steps.append((t, LEVEL[v]))
            elif v == 'fp': steps += [(t, LEVEL['f']), (t + 0.01, LEVEL['p'])]
            elif v == 'sfp': steps.append((t + 0.01, LEVEL['p']))
        steps.sort()

        def step_level(t):
            v = LEVEL['f']
            for ts, lv in steps:
                if ts <= t + 1e-9: v = lv
                else: break
            return v

        def next_mark(t, within):
            for ts, lv in steps:
                if t + 0.02 < ts <= t + within: return ts, lv
            return None

        spans = []  # (start, end, from, to)
        for ta, tb, sign in P['ramps']:
            mark = next_mark(tb - 0.5, 2.0)
            lv0 = step_level(ta)
            spans.append((ta, tb, lv0, mark[1] if mark else max(0.02, min(1.0, lv0 + 0.16 * sign))))
        for ta, sign in P['words']:
            mark = next_mark(ta, 16 * BPB)
            lv0 = step_level(ta)
            tb = mark[0] if mark else ta + 2 * BPB
            spans.append((ta, tb, lv0, mark[1] if mark else max(0.02, min(1.0, lv0 + 0.25 * sign))))
        spans.sort()

        def level(t):
            v = step_level(t)
            for ta, tb, a, b in spans:  # a later ramp wins; after a ramp ends, its end level holds until the next mark
                if ta <= t <= tb: v = a + (b - a) * (t - ta) / max(tb - ta, 1e-9)
                elif t > tb and not any(tb < ts <= t for ts, _ in steps) and step_level(t) == step_level(tb - 1e-6): v = b
            return v

        accents = {}
        for t, v in P['dynamics']:
            if v in ACCENTS: accents[round(t, 3)] = ACCENTS[v]
        for n in P['notes']:
            v = level(n['s']) + accents.get(round(n['s'], 3), 0.0) + (0.08 if n['acc'] else 0.0)
            if n['d'] >= 1.0:  # a long note inside a ramp follows it
                pts = [(0.0, level(n['s']))]
                b = 0.5
                while b < n['d'] - 1e-9: pts.append((b, level(n['s'] + b))); b += 0.5
                pts.append((n['d'], level(n['s'] + n['d'] - 1e-6)))
                if max(p[1] for p in pts) - min(p[1] for p in pts) > 0.04: n['line'] = pts
            n['v'] = max(0.02, min(1.0, v))
            if n['stacc']: n['d'] = min(n['d'], max(n['d'] * 0.5, 0.18))

    # fermatas: one extra bar of held sound each
    extra = sorted(f for f in fermatas if f <= end)
    def moved(t, ends_here=False):
        return t + BPB * sum(1 for f in extra if (f <= t + 1e-6 if not ends_here else f < t - 1e-6))
    for P in parts:
        for n in P['notes']:
            s, e = n['s'], n['s'] + n['d']
            s2 = moved(s)
            e2 = moved(e, ends_here=True)
            if any(abs(e - f) < 1e-6 for f in extra): e2 += BPB  # the note under the fermata is held
            n['s'], n['d'] = s2, e2 - s2
            if 'line' in n and any(abs(e - f) < 1e-6 for f in extra):
                n['line'].append((n['d'], n['line'][-1][1]))

    total_bars = last_bar + len(extra)
    out = {
        'title': 'Schubert, String Quartet No. 14 in D minor, D. 810 ("Death and the Maiden"), I. Allegro, bars 1-%d' % last_bar,
        'source': 'OpenScore String Quartets (CC0), via github.com/MALerLab/open-score-string-quartets',
        'tempo': tempo, 'bars': total_bars,
        # phrases (in the song's bars, after the fermata's extra bar) for the clips
        'phrases': [[0, 15, 'Introduction'], [15, 41, 'First theme'], [41, 52, 'Tutti'], [52, total_bars, 'Transition']],
        'parts': [],
    }
    for P in parts:
        rows = []
        for n in sorted(P['notes'], key=lambda n: (n['s'], n['p'])):
            row = [n['p'], round(n['s'], 4), round(n['d'], 4), round(n['v'], 2)]
            if 'line' in n: row.append([[round(b, 3), round(v, 2)] for b, v in n['line']])
            rows.append(row)
        out['parts'].append({'name': P['name'], 'inst': P['inst'], 'notes': rows})
    js = ('// Generated by apps/daw/tools/d810_excerpt.py: do not edit.\n'
          '// ' + out['title'] + '\n// Notes from ' + out['source'] + '.\n'
          '// Each note: [MIDI pitch, start beat, length in beats, velocity 0-1, optional dynamics line [[beat, level], ...]]\n'
          'window.SCORE_D810 = ' + json.dumps(out, separators=(',', ':')) + ';\n')
    return out, js


if __name__ == '__main__':
    path = sys.argv[1]
    last = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    tempo = float(sys.argv[3]) if len(sys.argv) > 3 else 126
    out, js = main(path, last, tempo)
    target = sys.argv[4] if len(sys.argv) > 4 else 'score_d810.js'
    open(target, 'w').write(js)
    for p in out['parts']:
        print(p['name'], len(p['notes']), 'notes')
    print('bars', out['bars'], 'tempo', out['tempo'], '-> %.0f s' % (out['bars'] * BPB * 60 / out['tempo']), '|', len(js) // 1024, 'KB')
