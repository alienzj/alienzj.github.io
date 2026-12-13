/** URL-safe slug shared by tag links and the tag route. */
export function tagSlug(tag: string): string {
  return (
    tag
      .toLowerCase()
      .trim()
      .replace(/[^a-z0-9]+/g, '-')
      .replace(/^-+|-+$/g, '') || 'tag'
  );
}
