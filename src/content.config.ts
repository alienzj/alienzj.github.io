import { defineCollection } from 'astro:content';
import { glob } from 'astro/loaders';
import { z } from 'astro/zod';

const blog = defineCollection({
	// Load Markdown and MDX files in the `src/content/blog/` directory.
	loader: glob({ base: './src/content/blog', pattern: '**/*.{md,mdx}' }),
	// Type-check frontmatter using a schema
	schema: ({ image }) =>
		z.object({
			title: z.string(),
			description: z.string(),
			// Transform string to Date object
			pubDate: z.coerce.date(),
			updatedDate: z.coerce.date().optional(),
			heroImage: z.optional(image()),
			tags: z.array(z.string()).optional(),
		}),
});

const projects = defineCollection({
	loader: glob({ base: './src/content/projects', pattern: '**/*.{md,mdx,json,yaml,yml}' }),
	schema: z.object({
		title: z.string(),
		description: z.string(),
		url: z.string().url(),
		tags: z.array(z.string()).optional(),
		category: z.string(),
		featured: z.boolean().optional().default(false),
		order: z.number().optional().default(999),
	}),
});

const dotfiles = defineCollection({
	// Keep the public docs surface intentional: AGENTS is the canonical agent
	// guide, while the CLAUDE/GEMINI symlinks are duplicates. CHECK.md and
	// github-student.md are private operational notes and must not be published.
	loader: glob({
		base: './src/content/dotfiles',
		pattern: ['docs/**/*.md', 'README.md', 'AGENTS.md', 'CHANGELOG.md'],
	}),
	schema: z.object({
		title: z.string().optional(),
		description: z.string().optional(),
	}),
});

const gallery = defineCollection({
	loader: glob({ base: './src/content/gallery', pattern: '**/*.{md,mdx,yaml,yml}' }),
	schema: ({ image }) =>
		z.object({
			title: z.string(),
			category: z.enum(['Sweden', 'China', 'Lab', 'Everyday']),
			location: z.string().optional(),
			date: z.coerce.date().optional(),
			image: image().optional(),
			art: z.enum(['sweden', 'china', 'lab', 'everyday']).optional(),
			alt: z.string(),
			caption: z.string().optional(),
			featured: z.boolean().optional().default(false),
			order: z.number().optional().default(999),
		}),
});

export const collections = { blog, projects, dotfiles, gallery };
