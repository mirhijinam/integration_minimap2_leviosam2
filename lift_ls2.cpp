// Адаптер LevioSAM2 0.5.0 для minimap2.
#include <charconv>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>
#include <mutex>
#include <queue>
#include <stdexcept>
#include "chain.hpp"
#include "lift.h"

struct Sequence {
	bool source = false;   // С этой последовательности переносим выравнивания.
	bool target = false;   // На эту последовательность переносим выравнивания.
	bool identity = false; // Последовательность сопоставлена сама с собой без изменения координат.
};

struct mm_lift_s {
	const mm_idx_t *mi;
	std::vector<Sequence> sequences; // Для каждого rid храним признаки из chain. Сами интервалы хранит ChainMap.
	// Все потоки используют одну карту ChainMap и один заголовок SAM.
	// Мьютекс разрешает только одному потоку за раз обращаться к ним при переносе.
	mutable std::mutex lock;
	std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header{sam_hdr_init(), sam_hdr_destroy};
	std::unique_ptr<chain::ChainMap> map;
};

// Читаем файл chain, который задаёт соответствие между позициями контига и хромосомы.
// Сверяем имена и длины с индексом minimap2 и проверяем, что запись покрывает весь контиг.
// Возвращаем записи chain в виде строки. ChainMap читает её из памяти без повторного открытия файла.
static std::string checked_chain(const char *path, mm_lift_t &ctx)
{
	std::ifstream input(path);
	if (!input) throw std::runtime_error("cannot open chain");
	std::string line, text;
	int src = -1, dst = -1, blocks = 0;
	int64_t left = 0, right = 0;
	size_t count = 0, line_no = 0;
	while (std::getline(input, line)) {
		++line_no;
		std::istringstream row(line);
		std::vector<std::string> f;
		for (std::string field; row >> field;) f.push_back(field);
		auto invalid = [&]() {
			return std::runtime_error("invalid or unsupported chain at line " + std::to_string(line_no));
		};
		auto number = [&](size_t i) {
			int64_t value;
			const auto &field = f.at(i);
			const char *end = field.data() + field.size();
			auto parsed = std::from_chars(field.data(), end, value);
			if (parsed.ec != std::errc{} || parsed.ptr != end || value < 0) throw invalid();
			return value;
		};
		if (f.empty()) {
			if (src >= 0) throw invalid();
			continue;
		}
		if (line.find('\0') != std::string::npos) throw invalid();
		if (src < 0) {
			// Оба + означают, что координаты контига и хромосомы идут в прямом направлении.
			if (f.size() != 13 || f[0] != "chain" || f[4] != "+" || f[9] != "+") throw invalid();
			src = mm_idx_name2id(ctx.mi, f[2].c_str());
			dst = mm_idx_name2id(ctx.mi, f[7].c_str());
			if (src < 0 || dst < 0 || ctx.sequences[src].source ||
			    number(3) != ctx.mi->seq[src].len || number(8) != ctx.mi->seq[dst].len ||
			    number(5) != 0 || number(6) != number(3) ||
			    number(10) >= number(11) || number(11) > number(8)) throw invalid();
			number(1);
			number(12);
			ctx.sequences[src].source = ctx.sequences[dst].target = true;
			// Блоки и разрывы должны в сумме покрыть оба интервала из заголовка.
			left = number(3);
			right = number(11) - number(10);
			blocks = 0;
			++count;
		} else {
			// Внутри блока позиции идут один к одному. Без разрыва достаточно одного блока.
			// При вставке или удалении генератор записывает два блока по обе стороны разрыва.
			if (f.size() != 1 && f.size() != 3) throw invalid();
			int64_t size = number(0);
			if (!size || size > left || size > right) throw invalid();
			left -= size;
			right -= size;
			if (f.size() == 3) {
				// dt — число оснований между блоками, которые есть только в контиге (вставка).
				// dq — число оснований, которые есть только в хромосоме (удаление в контиге).
				int64_t dt = number(1), dq = number(2);
				if (blocks++ || (dt && dq) || dt >= left || dq >= right) throw invalid();
				left -= dt;
				right -= dq;
			} else {
				if (left || right) throw invalid();
				ctx.sequences[src].identity = src == dst && blocks == 0;
				src = -1;
			}
		}
		for (size_t i = 0; i < f.size(); ++i) {
			if (i) text += ' ';
			text += f[i];
		}
		text += '\n';
	}
	if (input.bad() || src >= 0 || !count) throw std::runtime_error("empty or incomplete chain");
	return text;
}

// Создаём общий индекс переноса. Вспомогательный заголовок SAM повторяет порядок
// mi->seq, поэтому идентификатор tid в BAM совпадает с rid в minimap2.
extern "C" mm_lift_t *mm_lift_load(const char *path, const mm_idx_t *mi, int max_gap)
try {
	if (!path || !mi || !mi->h || max_gap < 0) return nullptr;
	auto ctx = std::make_unique<mm_lift_t>();
	ctx->mi = mi;
	ctx->sequences.resize(mi->n_seq);
	chain::LengthMap lengths;
	if (!ctx->header) return nullptr;
	for (uint32_t i = 0; i < mi->n_seq; ++i) {
		const auto &seq = mi->seq[i];
		if (seq.len > INT32_MAX) return nullptr;
		lengths.emplace_back(seq.name, seq.len);
		if (sam_hdr_add_line(ctx->header.get(), "SQ", "SN", seq.name, "LN",
		                     std::to_string(seq.len).c_str(), nullptr) < 0)
			return nullptr;
	}
	ctx->map = std::make_unique<chain::ChainMap>(checked_chain(path, *ctx), 0, max_gap, lengths);
	if (mm_verbose >= 3) fprintf(stderr, "[lift] using LevioSAM2 0.5.0 ChainMap\n");
	return ctx.release();
} catch (const std::exception &e) {
	fprintf(stderr, "[lift] LevioSAM2: %s\n", e.what());
	return nullptr;
} catch (...) {
	return nullptr;
}

// Вместе с контекстом освобождаем ChainMap и заголовок. Индекс mi принадлежит minimap2.
extern "C" void mm_lift_destroy(mm_lift_t *ctx)
{
	delete ctx;
}

// Последовательности, которые служат только источниками, попадают в @SQ только в режиме keep.
extern "C" int mm_lift_is_source_only(const mm_lift_t *ctx, uint32_t rid)
{
	return ctx && rid < ctx->sequences.size() && ctx->sequences[rid].source && !ctx->sequences[rid].target;
}

// Переносим координаты и CIGAR одним вызовом lift_segment через временную запись BAM в памяти.
// Если перенос не удался, вызывающий код сможет использовать исходное выравнивание.
extern "C" int mm_lift_reg(const mm_lift_t *ctx, mm_reg1_t *r, int *crossed_gap)
try {
	if (crossed_gap) *crossed_gap = 0;
	if (!ctx || !r || r->rid < 0 || (uint32_t)r->rid >= ctx->mi->n_seq) return MM_LIFT_ERR;
	const auto *mi = ctx->mi;
	const auto &seq = ctx->sequences[r->rid];
	if (!seq.source) return MM_LIFT_NOOP;
	const auto *p = r->p;
	const size_t words = sizeof(mm_extra_t) / sizeof(uint32_t);
	if (!p || !p->n_cigar || words + p->n_cigar > p->capacity ||
	    r->qs < 0 || r->qe <= r->qs || r->rs < 0 || r->re <= r->rs ||
	    (uint32_t)r->re > mi->seq[r->rid].len ||
	    bam_cigar2qlen(p->n_cigar, p->cigar) != r->qe - r->qs ||
	    bam_cigar2rlen(p->n_cigar, p->cigar) != r->re - r->rs) return MM_LIFT_ERR;
	if (seq.identity) return MM_LIFT_OK; // Сохраняем операции = и X при тождественном переносе.
	// Для chain +/+ достаточно длины выровненной части рида. lift_segment не читает
	// сами основания и не разворачивает рид, поэтому в BAM можно подставить N.
	const int len = r->qe - r->qs;
	std::unique_ptr<bam1_t, decltype(&bam_destroy1)> bam(bam_init1(), bam_destroy1);
	if (!bam || bam_set1(bam.get(), 1, "q", r->rev ? BAM_FREVERSE : 0, r->rid, r->rs, 0,
	                     r->p->n_cigar, r->p->cigar, -1, -1, 0, len,
	                     std::string(len, 'N').c_str(), nullptr, 0) < 0)
		return MM_LIFT_ERR;

	{
		std::lock_guard<std::mutex> guard(ctx->lock);
		if (crossed_gap) {
			// Правая граница re не входит в интервал. Сравниваем блоки первого и последнего оснований.
			const char *name = mi->seq[r->rid].name;
			*crossed_gap = ctx->map->get_start_rank(name, r->rs) != ctx->map->get_start_rank(name, r->re - 1);
		}
		std::string target;
		// true выбирает текущий конец пары. Спаривание выполняется позже в map.c.
		if (!ctx->map->lift_segment(bam.get(), ctx->header.get(), ctx->header.get(), true, target))
			return MM_LIFT_UNLIFTABLE;
	}

	const auto &core = bam->core;
	uint32_t *ops = bam_get_cigar(bam.get());
	uint32_t n = core.n_cigar;
	int clip[2] = {};
	if (core.tid < 0 || (uint32_t)core.tid >= mi->n_seq || core.pos < 0 ||
	    bam_cigar2qlen(n, ops) != len) return MM_LIFT_ERR;
	// Soft clipping (S) показывает, сколько оснований на концах рида осталось вне выравнивания.
	// Убираем крайние S из внутреннего CIGAR и учитываем их длины в границах qs и qe.
	// При записи SAM minimap2 вычислит длины концевых операций по этим границам.
	if (n && bam_cigar_op(ops[0]) == BAM_CSOFT_CLIP) {
		clip[0] = bam_cigar_oplen(ops[0]);
		++ops, --n;
	}
	if (n && bam_cigar_op(ops[n-1]) == BAM_CSOFT_CLIP) {
		clip[1] = bam_cigar_oplen(ops[n-1]);
		--n;
	}
	const auto end = core.pos + bam_cigar2rlen(n, ops);
	if (!n || clip[0] + clip[1] >= len || end <= core.pos || end > mi->seq[core.tid].len)
		return MM_LIFT_ERR;
	// Меняем хит только после всех проверок. В capacity входят и заголовок mm_extra_t, и операции CIGAR.
	if (n > UINT32_MAX - words) return MM_LIFT_ERR;
	if (n + words > r->p->capacity) {
		auto *larger = static_cast<mm_extra_t *>(std::realloc(r->p, (n + words) * sizeof(uint32_t)));
		if (!larger) return MM_LIFT_ERR;
		r->p = larger;
		r->p->capacity = n + words;
	}
	std::memcpy(r->p->cigar, ops, n * sizeof(uint32_t));
	r->p->n_cigar = n;
	r->rid = core.tid, r->rs = core.pos, r->re = end;
	// При rev = 1 с референсом выровнена обратная комплементарная последовательность рида.
	// Операции CIGAR идут слева направо по референсу, а qs и qe заданы для исходного рида.
	// Поэтому при rev = 1 начальная S уменьшает qe, а конечная S увеличивает qs.
	r->qs += clip[r->rev], r->qe -= clip[!r->rev];
	return MM_LIFT_OK;
} catch (...) {
	return MM_LIFT_ERR;
}
