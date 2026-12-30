export const project = {
  id: 'varifold-signatures',
  title: 'Varifold Signatures for Evolving Shapes',
  subtitle: 'for Evolving Shapes',
  question: 'Can a temporal signature of varifold embeddings distinguish the order of deformations when each frame is remeshed independently?',
  instructions: {
    square: 'Can remeshing create signed area without any motion? Compare midpoint samples with exact edges.',
    phase: 'Shift the first sample, then reverse the path. Test whether the same rule holds for a figure eight.',
    delay: 'Compare positive and negative lags. Can frame error, difference error or area gap tell them apart?',
    lag: 'In this example, when do the two signatures differ, and does the start index matter? Then compare the paired cross-area.'
  },
  // Papers to reread beside each experiment. Used for links only.
  related: {
    square: ['quantization', 'ito'], phase: ['conjugation', 'uniqueness'],
    delay: ['primer', 'signature-kernel'], lag: ['conjugation', 'signature-kernel', 'primer']
  },
  first: ['varishape', 'gram-hankel', 'quantization', 'signature-kernel', 'varigrad', 'sde-scores'],
  experiments: {
    square: { title: 'Stationary square', defaults: { n: 8, step: 0, reverse: false, repeat: true, exact: false } },
    phase: { title: 'Phase & reversal', defaults: { phase: 0, reverse: false, eight: false } },
    delay: { title: 'Opposite delays', defaults: { degrees: 45 } },
    lag: { title: 'Sign of the lag', defaults: { degrees: 45, start: 0, depth: 3 } }
  }
};

export const kinds = ['Assumption', 'Established result', 'Personal proof', 'Numerical evidence', 'Conjecture', 'Refutation', 'Open question'];
export const stages = ['Unread', 'Reading', 'Finished'];

// Version 1 had no version field. See migrate() in store.js.
export const version = 2;

export function initialState() {
  return {
    version, current: project.first[0], reading: {}, lastLab: 'square',
    next: 'square', blocker: 'How much of the measured area comes from changing the mesh alone?',
    checkpoint: 'Start with Hartman et al., §§2.1–2.3. Reconstruct Eq. (4) and locate the supervision.',
    activity: null, nextMeeting: '', meetingDraft: null, meetings: [],
    settings: Object.fromEntries(Object.entries(project.experiments).map(([id,x]) => [id,{...x.defaults}])),
    outline: [
      { id: 'prior', title: 'Prior work', kind: 'Established result',
        text: 'Hartman et al. use a varifold gradient as a feature. Their Eq. (4) measures interpolation and extrapolation errors in latent coordinates. Pierson et al. compare shape sequences using Gram–Hankel matrices.' },
      { id: 'claim', title: 'Falsifiable claim', kind: 'Conjecture',
        text: 'For a fixed closed polygonal path, a cyclic shift of the starting vertex preserves signed area. Test every starting sample and compare the results to the original area.' },
      { id: 'failure', title: 'Failure case', kind: 'Refutation',
        text: 'Zero signed area does not imply that a path is constant. In the sampled figure eight the two lobes contribute equal and opposite areas.' },
      { id: 'question', title: 'Discussion question', kind: 'Open question',
        text: 'What additional measurement could distinguish the two opposite delays when the three baseline scores tie?' }
    ]
  };
}
