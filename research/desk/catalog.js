// IDs are permanent. The first-pass order belongs to the project.
const arxiv = id => 'https://arxiv.org/abs/' + id;
export const papers = [
  {
    id: 'varishape', group: 'First pass', authors: 'Hartman, Bauer & Charon',
    title: 'Self Supervised Networks for Learning Latent Space Representations of Human Body Scans and Motions',
    url: 'https://arxiv.org/html/2411.03475v1',
    prompt: 'Read §§2.1–2.3 and 3.2. Reconstruct Eq. (4) from memory. Where does the varifold gradient enter as a feature? Which losses use corresponding vertices or latent coordinates? Check §4.2, Fig. 9 and Appendix B. What does the density estimator sample? Mark where a proposed loss on decoded surfaces would enter.'
  },
  {
    id: 'gram-hankel', group: 'First pass', authors: 'Pierson, Daoudi & Arguillère',
    title: '3D Shape Sequence of Human Comparison and Classification using Current and Varifolds',
    url: 'https://www.ecva.net/papers/eccv_2022/papers_ECCV/papers/136630514.pdf',
    prompt: 'Trace one sequence from varifold frames to Gram–Hankel comparison. Sketch the effect of replacing only the temporal descriptor. For this retrieval baseline, check reversal, cyclic shifts and speed changes separately.'
  },
  {
    id: 'quantization', group: 'First pass', authors: 'Hsieh & Charon',
    title: 'Metrics, quantization and registration in varifold spaces', url: arxiv('1903.11196'),
    prompt: 'List the spatial and tangent kernel hypotheses for separation and approximation by finite measures. Distinguish exact subdivision, midpoint quadrature and replacement of the polygon. Does the theorem give the rate needed for this mesh rule?'
  },
  {
    id: 'signature-kernel', group: 'First pass', authors: 'Lee & Oberhauser',
    title: 'The Signature Kernel', url: arxiv('2305.04625'),
    prompt: 'Trace the lift from a static kernel through a Hilbert-space path to a sequential kernel. Review the evolving point cloud. Work out two reversed increments and a retraced path. When do we need an initial-shape term or time channel?'
  },
  {
    id: 'varigrad', group: 'First pass', authors: 'Zouaoui, Cerqueira, Arguillère, Bauer, Charon, Daoudi & Hartman',
    title: 'Mesh-Agnostic Refinement Models for Latent Space Encoding of 3D Human Body Shapes',
    url: 'https://arxiv.org/html/2611.03285v1',
    prompt: 'Skim §4 on VariGrad, §10.3 on target meshes and §11 on limitations and motion generation. Which frame tests must be repeated on sequences? Distinguish a finite vector of varifold gradients from a full kernel embedding.'
  },
  {
    id: 'sde-scores', group: 'First pass', authors: 'Issa, Horvath, Lemercier & Salvi',
    title: 'Non-adversarial training of Neural SDEs with signature kernel scores',
    url: 'https://proceedings.neurips.cc/paper_files/paper/2023/hash/2460396f2d0d421885997dd1612ac56b-Abstract.html',
    alternate: arxiv('2305.16274'),
    prompt: 'Check the scoring rule, sampling assumptions and differentiation. Write down the generated–generated term and explain its role in diversity. Which parts transfer to paired reconstruction? Which require independent clips?'
  },
  {
    id: 'non-oriented', group: 'Mesh stability', authors: 'Charon & Trouvé',
    title: 'The varifold representation of non-oriented shapes for diffeomorphic registration', url: arxiv('1304.6108'),
    prompt: 'Revisit the definition, orientation symmetry and geometric interpretation of the kernel.'
  },
  {
    id: 'elastic', group: 'Mesh stability', authors: 'Bauer, Bruveris, Charon & Møller-Andersen',
    title: 'A relaxed approach for curve matching with elastic metrics', url: arxiv('1803.10893'),
    prompt: 'Separate the elastic path cost from endpoint attachment. Where would a whole-path comparison fit?'
  },
  {
    id: 'sequential', group: 'Mesh stability', authors: 'Király & Oberhauser',
    title: 'Kernels for Sequentially Ordered Data', url: 'https://jmlr.org/papers/v20/16-314.html',
    prompt: 'Compare the temporal discretization hypotheses with a sequence whose spatial approximation changes at every frame.'
  },
  {
    id: 'ito', group: 'Mesh stability', authors: 'Friz & Oberhauser',
    title: 'Non-standard approximations of the Itô-map', url: arxiv('0808.0337'),
    prompt: 'Read the Sussmann example for the mechanism behind accumulating area. Give a separate argument for the mesh construction and rate.'
  },
  {
    id: 'discrete', group: 'Mesh stability', authors: 'Cerqueira, Hartman, Klassen & Bauer',
    title: 'Sobolev Metrics on Spaces of Discrete Regular Curves', url: arxiv('2409.02351'),
    prompt: 'Separate completeness at fixed discretization from uniform estimates as vertex count grows.'
  },
  {
    id: 'surfaces', group: 'Mesh stability', authors: 'Bauer, Maor & Wirth',
    title: 'Completeness of reparametrization-invariant Sobolev metrics on the space of surfaces', url: arxiv('2512.01566'),
    prompt: 'In §5, especially Lemmas 5.3 and 5.5, which geometric bounds on metric balls might control quadrature constants? Identify any extra mesh regularity needed.'
  },
  {
    id: 'diffusion', group: 'Motion learning', authors: 'Tevet et al.',
    title: 'Human Motion Diffusion Model', url: arxiv('2209.14916'),
    prompt: 'Review velocity and contact objectives. Which baselines can be evaluated on unregistered observations?'
  },
  {
    id: 'logsig', group: 'Motion learning', authors: 'Liao et al.',
    title: 'Logsig-RNN: a novel network for robust and efficient skeleton-based action recognition', url: arxiv('2110.13008'),
    prompt: 'Compare skeletal motion signatures with signatures of latent poses. How would you isolate the value of the surface representation?'
  },
  {
    id: 'goursat', group: 'Motion learning', authors: 'Salvi, Cass, Foster, Lyons & Yang',
    title: 'The Signature Kernel is the solution of a Goursat PDE', url: arxiv('2006.14794'),
    prompt: 'After testing level two, study the PDE and its approximation. Count frame kernel assembly and PDE solver costs separately.'
  },
  {
    id: 'moments', group: 'Motion learning', authors: 'Chevyrev & Oberhauser',
    title: 'Signature moments to characterize laws of stochastic processes', url: arxiv('1810.10971'),
    prompt: 'Check normalization and path-space assumptions before claiming separation of laws of shape trajectories.'
  },
  {
    id: 'primer', group: 'Invariance', authors: 'Chevyrev & Kormilitzin',
    title: 'A Primer on the Signature Method in Machine Learning', url: arxiv('1603.03788'),
    prompt: 'Review signed area, concatenation and time augmentation.'
  },
  {
    id: 'uniqueness', group: 'Invariance', authors: 'Hambly & Lyons',
    title: 'Uniqueness for the signature of a path of bounded variation and the reduced path group', url: arxiv('math/0507536'),
    prompt: 'Check tree-like equivalence and the uniqueness theorem’s scope before extending it to Hilbert-valued paths.'
  },
  {
    id: 'conjugation', group: 'Invariance', authors: 'Diehl, Preiß & Reizenstein',
    title: 'Conjugation, loop and closure invariants of the iterated-integrals signature', url: arxiv('2412.19670'),
    prompt: 'Which loop features survive changes of starting phase? Test reversal and zero-area loops separately.'
  }
];
