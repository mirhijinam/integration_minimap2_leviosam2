#ifndef MM_LIFT_H
#define MM_LIFT_H

#include "minimap.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Контекст переноса координат доступен при сборке с LEVIOSAM=1. */
typedef struct mm_lift_s mm_lift_t;

/* ERR - ошибка адаптера,
 * UNLIFTABLE - отказ LevioSAM2,
 * NOOP - последовательность не указана в chain как источник.
 */
enum { MM_LIFT_ERR = -1, MM_LIFT_OK, MM_LIFT_UNLIFTABLE, MM_LIFT_NOOP };

/* Если LevioSAM2 не смог перенести выравнивание с контига на хромосому,
 * параметр --lift-unmapped определяет, что попадёт в SAM.
 * unmap (по умолчанию) - при отказе для лучшего или основного выравнивания
 *     пометить рид как невыровненный. При отказе для вторичного убрать только его.
 * keep - оставить исходное выравнивание на контиге.
 * drop - удалить это выравнивание. Если других не осталось, не выводить рид.
 */
enum { MM_LIFT_UNMAP, MM_LIFT_KEEP, MM_LIFT_DROP };

/* Загружает chain для всех потоков. Индекс mi должен содержать таблицу имён
 * и оставаться доступным до вызова mm_lift_destroy. При ошибке возвращает NULL. */
mm_lift_t *mm_lift_load(const char *path, const mm_idx_t *mi, int max_gap);

/* Освобождает контекст после завершения работы всех потоков. */
void mm_lift_destroy(mm_lift_t *ctx);

/* Возвращает 1, если в chain есть перенос с этой последовательности,
 * но нет ни одного переноса на неё. Например, с контига переносим
 * выравнивания на chr1, а на сам контиг ничего не переносим. */
int mm_lift_is_source_only(const mm_lift_t *ctx, uint32_t rid);

/* Переносит одно выравнивание. При успехе обновляет rid, [rs,re), [qs,qe)
 * и CIGAR, при необходимости расширяя буфер r->p. При отказе сохраняет исходный хит.
 * Если crossed_gap задан, отмечает в нём пересечение границы блоков chain. */
int mm_lift_reg(const mm_lift_t *ctx, mm_reg1_t *r, int *crossed_gap);

#ifdef __cplusplus
}
#endif
#endif
