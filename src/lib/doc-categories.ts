/** Category config for the public dotfiles documentation sidebar. */
export interface DocMeta {
  section: string;
  title: string;
}

const docs: Record<string, DocMeta> = {
  // Start here
  readme: { section: 'Start Here', title: 'Overview — HeyOS' },
  agents: { section: 'Start Here', title: 'Agent Guide' },
  changelog: { section: 'Start Here', title: 'Changelog' },

  // Foundations
  'nix-expressions': { section: 'Foundations', title: 'Nix Expressions & Module System' },
  packages: { section: 'Foundations', title: 'Package Hierarchy & Derivations' },
  toolchain: { section: 'Foundations', title: 'Hey Toolchain & CLI' },
  path: { section: 'Foundations', title: 'PATH Construction & Discovery' },
  workflow: { section: 'Foundations', title: 'Development Workflow' },

  // Desktop
  desktop: { section: 'Desktop', title: 'Desktop Environment & Compositors' },
  themes: { section: 'Desktop', title: 'Dynamic Theme System' },
  software: { section: 'Desktop', title: 'Software Customization & Privacy' },
  media: { section: 'Desktop', title: 'Media Stack & mpv' },
  fcitx5: { section: 'Desktop', title: 'Fcitx5 & Rime Input Methods' },
  keybindings: { section: 'Desktop', title: 'Keybindings & Input' },
  tmux: { section: 'Desktop', title: 'Tmux & Terminal Multiplexers' },
  'shell-history': { section: 'Desktop', title: 'Shell History & Atuin' },
  noter: { section: 'Desktop', title: 'Note-Taking & Zotero' },

  // Editors & AI
  editors: { section: 'Editors & AI', title: 'Multi-Editor Setup' },
  neovim: { section: 'Editors & AI', title: 'Neovim LSP/DAP' },
  'ai-language-idioms': { section: 'Editors & AI', title: 'AI Language Idioms' },
  'ai-parallel-workflow': { section: 'Editors & AI', title: 'Parallel Agent Workflow' },
  'ai-agent-infrastructure-automation': { section: 'Editors & AI', title: 'Agent Infrastructure Automation' },

  // Security
  security: { section: 'Security', title: 'Security Overview' },
  'security-hardening': { section: 'Security', title: 'Seven-Layer Hardening' },
  'security-auth-logic': { section: 'Security', title: 'Authentication Logic' },
  'vulnerability-response': { section: 'Security', title: 'Vulnerability Response' },
  'git-signing': { section: 'Security', title: 'Git SSH Signing' },
  luks: { section: 'Security', title: 'LUKS Keyfile Management' },
  luks_cn: { section: 'Security', title: 'LUKS 密钥管理（中文）' },
  kerberos: { section: 'Security', title: 'Kerberos & SSH GSSAPI' },

  // Networking
  'networking-vpn': { section: 'Networking', title: 'Tailscale & Headscale' },
  'networking-globalprotect': { section: 'Networking', title: 'GlobalProtect VPN' },
  'networking-umu-vpn': { section: 'Networking', title: 'Umeå University VPN' },
  'networking-proxy': { section: 'Networking', title: 'Proxy, Tunnels & Sing-box' },
  'networking-topology': { section: 'Networking', title: 'Network Topology' },
  'networking-ddns': { section: 'Networking', title: 'Dynamic DNS' },
  'networking-firewall': { section: 'Networking', title: 'Firewall Architecture' },
  router: { section: 'Networking', title: 'ASUS Router Customizations' },
  'sing-box': { section: 'Networking', title: 'Sing-box Operations' },
  ssh: { section: 'Networking', title: 'SSH Architecture' },
  'web-services': { section: 'Networking', title: 'Web Services & Nginx' },
  'network-debugging': { section: 'Networking', title: 'Network Debugging' },
  'overseas-cn-services': { section: 'Networking', title: 'Accessing Chinese Services Abroad' },

  // Services
  'sso-identity': { section: 'Services', title: 'SSO & Identity Management' },
  'family-chat-platform': { section: 'Services', title: 'Family Chat & AI Platform' },
  'containers-virt': { section: 'Services', title: 'Containers & Virtualization' },
  'rdpwindows-wsl-arch': { section: 'Services', title: 'RDP Windows & WSL Arch' },
  'systemd-services': { section: 'Services', title: 'Systemd Services' },
  email: { section: 'Services', title: 'Self-Hosted Email' },

  // Storage & Hardware
  'storage-disko': { section: 'Storage & Hardware', title: 'Storage & Disko' },
  persistence: { section: 'Storage & Hardware', title: 'Persistence & Impermanence' },
  'rclone-fuse-under-the-hood': { section: 'Storage & Hardware', title: 'rclone FUSE Internals' },
  hardware: { section: 'Storage & Hardware', title: 'Hardware Profiles' },
  'hardware-ai-architectures': { section: 'Storage & Hardware', title: 'AI PC & ARM Architectures' },
  'hardware-c6h-stability': { section: 'Storage & Hardware', title: 'C6H / Ryzen Stability' },
  'power-management': { section: 'Storage & Hardware', title: 'Power Management' },
  backup: { section: 'Storage & Hardware', title: 'Backup & Restic' },

  // Data & AI
  'data-science': { section: 'Data & AI', title: 'Data Science Suite' },
  'ai-ml': { section: 'Data & AI', title: 'AI/ML Infrastructure' },
  trireader: { section: 'Data & AI', title: 'TriReader Offline Reader' },

  // Operations
  ops: { section: 'Operations', title: 'Fleet Operations' },
  'refactor-plan': { section: 'Operations', title: 'Refactoring Plan' },
  'sbc-opi5p': { section: 'Operations', title: 'Orange Pi 5 Plus Setup' },
  'service-audit': { section: 'Operations', title: 'Service Audit & Log Scanning' },
  'homelab-bootstrap': { section: 'Operations', title: 'Homelab Bootstrap' },
  'documentation-infra': { section: 'Operations', title: 'Documentation Infrastructure' },
  'bin-scripts': { section: 'Operations', title: 'Bin Scripts Reference' },
  darwin: { section: 'Operations', title: 'macOS (nix-darwin)' },
};

/** Section display order */
export const sectionOrder = [
  'Start Here',
  'Foundations',
  'Desktop',
  'Editors & AI',
  'Security',
  'Networking',
  'Services',
  'Storage & Hardware',
  'Data & AI',
  'Hosts',
  'Operations',
];

/** One-line context for each documentation section. */
export const sectionDescriptions: Record<string, string> = {
  'Start Here': 'The project overview, agent guide, and release history.',
  Foundations: 'The module system, packages, toolchain, and daily development loop.',
  Desktop: 'Compositors, dynamic theming, input methods, terminals, and media.',
  'Editors & AI': 'Neovim, multi-editor workflows, and the agent toolchain.',
  Security: 'Boot, disk, secrets, identity, and the seven-layer hardening model.',
  Networking: 'Tailscale, sing-box, Nginx, DNS, firewall rules, and remote access.',
  Services: 'Self-hosted applications, containers, identity, email, and chat.',
  'Storage & Hardware': 'Disko, impermanence, backup, power, and machine profiles.',
  'Data & AI': 'Python/R environments, Jupyter, Ollama, and scientific AI.',
  Hosts: 'Per-host composition, provisioning notes, and deployment specifics.',
  Operations: 'Fleet deployment, audits, bootstrap, scripts, and docs infrastructure.',
};

export function getDocMeta(slug: string): DocMeta {
  // Astro collection ids may be "docs/foo" or "readme"; normalize both.
  const key = slug.replace(/^docs\//, '').toLowerCase();
  if (docs[key]) return docs[key];
  // Hosts: slug like "docs/hosts/bio-alpha"
  if (key.startsWith('hosts/')) {
    const hostname = key.replace('hosts/', '');
    return { section: 'Hosts', title: `Host: ${hostname}` };
  }
  // Fallback: derive title from filename
  const name = key.split('/').pop() || key;
  return { section: 'Other', title: name.replace(/-/g, ' ').replace(/\b\w/g, (c) => c.toUpperCase()) };
}

export function groupBySection(
  entries: { slug: string }[],
): { section: string; items: { slug: string; title: string }[] }[] {
  const map = new Map<string, { slug: string; title: string }[]>();
  for (const e of entries) {
    const meta = getDocMeta(e.slug);
    if (!map.has(meta.section)) map.set(meta.section, []);
    map.get(meta.section)!.push({ slug: e.slug, title: meta.title });
  }
  return sectionOrder
    .filter((sec) => map.has(sec))
    .map((section) => ({ section, items: map.get(section)! }))
    .concat(
      [...map.entries()]
        .filter(([sec]) => !sectionOrder.includes(sec))
        .map(([section, items]) => ({ section, items })),
    );
}
