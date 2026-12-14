<?php
declare(strict_types=1);
namespace Wimp\Shared;
use RuntimeException;

/** A release-bound, read-only catalogue. Only requested hash buckets enter PHP memory. */
final class PlotLabels {
    private $file;
    private array $offsets;
    private int $start;
    private array $buckets = [];
    public readonly string $revision;

    public function __construct(string $path, string $release) {
        $this->file = fopen($path, 'rb');
        if (!$this->file) throw new RuntimeException('Cannot open plot labels');
        try {
            $line = fgets($this->file, 16384);
            $header = json_decode($line ?: '', true, 16, JSON_THROW_ON_ERROR);
            $this->start = ftell($this->file);
            $this->offsets = $header['offsets'] ?? [];
            if (!in_array($header['format'] ?? null, [1, 2], true) || ($header['release_id'] ?? null) !== $release
                || !preg_match('/^[0-9a-f]{64}$/D', $header['revision'] ?? '')
                || count($this->offsets) !== 257 || $this->offsets[0] !== 0
                || $this->offsets[256] + $this->start !== fstat($this->file)['size']) {
                throw new RuntimeException('Invalid plot-label release or index');
            }
            $last = 0;
            foreach ($this->offsets as $offset) {
                if (!is_int($offset) || $offset < $last) throw new RuntimeException('Invalid plot-label offsets');
                $last = $offset;
            }
            $this->revision = $header['revision'];
        } catch (\Throwable $error) {
            if (is_resource($this->file)) {
                fclose($this->file);
                $this->file = null;
            }
            throw $error;
        }
    }

    public function __destruct() {
        if(is_resource($this->file))fclose($this->file);
    }

    public function attach(array $rows): array {
        foreach ($rows as &$row) {
            $id = $row['gene_id'];
            $bucket = ord(hash('sha256', $id, true)[0]);
            if (!isset($this->buckets[$bucket])) {
                $size = $this->offsets[$bucket+1] - $this->offsets[$bucket];
                if (fseek($this->file, $this->start + $this->offsets[$bucket]) !== 0 || $size < 2)
                    throw new RuntimeException('Cannot seek plot labels');
                $raw = fread($this->file, $size);
                if ($raw === false || strlen($raw) !== $size) throw new RuntimeException('Incomplete plot labels');
                $this->buckets[$bucket] = json_decode($raw, true, 4, JSON_THROW_ON_ERROR);
            }
            if (!array_key_exists($id, $this->buckets[$bucket]))
                throw new RuntimeException('Locus missing from plot-label release');
            $entry = $this->buckets[$bucket][$id];
            if (is_array($entry)) {
                if (!array_is_list($entry) || count($entry) !== 2 || !is_string($entry[1]) || $entry[1] === '')
                    throw new RuntimeException('Invalid RefGen v5 symbol entry');
                $row['refgen_v5_symbol'] = $entry[1];
                $entry = $entry[0];
            }
            if ($entry !== null && !is_string($entry)) throw new RuntimeException('Invalid plot code');
            $row['plot_code'] = $entry;
            if (isset($row['relationship_by_seed'])) {
                $direct = array_filter($row['relationship_by_seed'], fn($r) => $r['relationship_type'] === 'ortholog');
                $row['direct_orthologue_of'] = array_values(array_unique(array_column($direct, 'source_gene')));
                sort($row['direct_orthologue_of'], SORT_STRING);
            }
        }
        unset($row);
        return $rows;
    }
}
